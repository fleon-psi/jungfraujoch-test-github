# Security

Jungfraujoch is a data-acquisition and analysis system for X-ray detectors, designed to run
**inside a controlled facility network**. This document describes what the software does and does
not protect against, the known limitations, and the per-dataset bearer tokens that protect read
access to a collection's data.

## Threat model and scope

The security model targets a **semi-trusted internal facility network**. The concern is a peer on
that network reaching a Jungfraujoch service with **little or no effort** — a mistyped host/port, a
curious colleague, a mis-pointed script, a stray browser tab — not a determined attacker and not
passive wire capture (which is the responsibility of the network layer: 802.1x, VLANs, facility
infrastructure).

The asset that matters most is the **confidentiality of live analysis data**: the diffraction
images and derived metadata (unit cell, resolution, spot counts, sample name) that reveal *which
sample is being measured*. This matters for industrial and proprietary experiments. By contrast,
**acquisition control** (start / stop / configure) is treated as low risk — scientists operate their
own experiments and there is little to gain from restricting it.

Security is **best-effort**: measures that materially impede normal operation get turned off, so the
design favours a few high-value, low-friction controls over comprehensive lockdown.

> **Out of scope.** Jungfraujoch is **not** designed to be exposed to an untrusted network or the
> public internet. Do not do this.

## 1. Good practice — what is and is not protected

### What you can secure (and should)

These controls work and a deployment should apply them (see also `DEPLOYMENT.md`):

- **Network isolation.** Keep the broker and its data streams on a controlled segment. The
  broker ↔ writer ↔ receiver traffic should run on a **dedicated back-end network**, with the
  data-socket addresses pinned to that interface and the ports firewalled.
- **Reverse proxy for TLS.** The broker speaks plain HTTP. To get HTTPS, put a reverse proxy
  (Apache / nginx) in front that terminates TLS, and start the broker with `127.0.0.1:<port>` as
  its port argument (`jfjoch_broker <config.json> 127.0.0.1:5232`), so that only the proxy on the
  same host can reach it. Given a port alone, the broker listens on all interfaces. The desktop viewer supports `https://` endpoints — choose the scheme in the *Open HTTP
  Connection* dialog.
- **Filesystem confinement of written data.** The writer creates NXmx HDF5 files on shared
  storage. Confidentiality of that data **at rest** is enforced by the filesystem: run the writer
  under a dedicated identity and use directory ownership / ACLs (and setgid) so that only the owning
  experiment can read its files.
- **Firewall the ZeroMQ ports.** The image / preview / metadata / republish streams have no access
  control of their own (see below), so restrict who can reach those ports at the network layer.
- **Bearer tokens for the data of a collection.** Start a collection with `tokens` in the `/start`
  body and the broker's read endpoints for that dataset (statistics, buffered images, plots, live
  rugnux results) answer only to a request carrying one of them. This is set per collection by
  whoever starts it; there is nothing to configure in the broker. See §3 for the endpoints and the
  clients.

### What the software does NOT provide

The gaps are listed explicitly so a deployment does not assume protection that is not there:

- **No authentication for acquisition control, and no read protection unless a collection asks for
  it.** Anyone who can reach the broker's host and port can start, cancel, initialize and
  reconfigure; these endpoints take no token. The read endpoints of a dataset (live images, unit
  cell, resolution, sample metadata) are protected only while the dataset was started with `tokens`
  (§3); a collection started without them is readable by anyone who can reach the broker, and its
  confidentiality depends entirely on network / firewall isolation.
- **No transport encryption in the broker.** The broker serves plain HTTP; there is no built-in TLS.
  Encryption must be provided by a reverse proxy. Without it the tokens themselves cross the
  network in clear, in the `/start` body and in every `Authorization` header.
- **No access control or encryption on the ZeroMQ streams.** The preview, metadata, image, and
  republish streams are unauthenticated sockets. Any peer that can connect can subscribe to live
  data. For the image `PUSH` stream specifically, an accidental extra consumer does not merely
  eavesdrop — a `PULL` peer is load-balanced into the stream and will *divert* images away from the
  real writer.
- **No user accounts.** The broker has no concept of users, roles or logins. A token belongs to a
  dataset, not to a person: everyone holding it has the same read access, and nobody needs one to
  control the acquisition.
- **No application-level audit trail** of who accessed or changed what.

### Recommended deployment checklist

- [ ] Broker and back-end streams on an isolated network; **never** exposed to a general/untrusted network.
- [ ] ZeroMQ data-socket addresses pinned to the back-end interface; ports firewalled to known peers.
- [ ] TLS terminated by a reverse proxy; the broker started with `127.0.0.1:<port>` behind it.
- [ ] Collections with confidential data started with `tokens`, handed only to those who may read the data.
- [ ] Writer run under a dedicated identity; data directories owned / ACL'd per experiment (setgid) so users read only their own data.
- [ ] ZeroMQ compatibility streams (preview / metadata / republish) enabled only if actually consumed, and only on the trusted back-end.

## 2. Known issues

| # | Issue | Impact | Mitigation today |
|---|-------|--------|------------------|
| 1 | Broker HTTP API has no authentication for control, and read access is protected only per dataset | Anyone who can reach it can start / stop / configure; a dataset started without `tokens` is readable by anyone | Per-dataset bearer tokens (§3) for the read endpoints; network / firewall isolation for the rest |
| 2 | Broker serves plain HTTP, on all interfaces unless started with `<address>:<port>` | Reachable from anywhere routable; no encryption | Bind to `127.0.0.1` behind a TLS reverse proxy, or expose only on the trusted segment |
| 3 | ZeroMQ preview / metadata / image / republish streams are unauthenticated and unencrypted | Live-data exfiltration; a rogue `PULL` on the image stream diverts/steals images | Firewall the ports; run only on the back-end network |
| 4 | Web frontend has no login | The bundled UI takes a dataset token (key button) but nothing identifies its user | Serve and reach it only on the trusted network |

**Input robustness.** Services parse framed data from peers on the (trusted) data path. Hardening of
untrusted-frame handling (size caps, overflow guards) is ongoing; these paths are not intended to
face an untrusted network.

## 3. Authenticated read access — per-dataset bearer tokens

The confidential **read** endpoints are protected with a **best-effort, low-friction** scheme;
acquisition control stays open.

**How it works.** `/start` accepts an optional list of `tokens` - plain strings, any number, all
equivalent. A typical pair is one constant beamline secret and one secret minted for the
experiment, so both the beamline staff and the experiment's own users can open the data. While the
current dataset has tokens, the endpoints below answer `401` unless the request carries
`Authorization: Bearer <one of them>`; the 401 says nothing about the dataset. Every accepted
`/start` replaces the previous tokens, so a run started without them is open, and the next run's
users cannot read this one. No endpoint returns the tokens; the broker only compares strings
(constant-time) and keeps them in memory. Whoever runs `/start` hands the token to the viewers.
An accepted `/start` also clears what the previous run left readable - its statistics, plots and
buffered images - in the same step that installs the new tokens, so the previous run is never
served under the new tokens, and the new run's name never under the old ones. A refused `/start`
(wrong state, invalid settings) changes nothing. `/initialize` drops the tokens together with
everything they protected - the dataset's settings, results, images, plots, live rugnux status and
the record of its collection - so the broker is left as open and as empty as a freshly started one.

| Endpoint | With tokens set |
|----------|-----------------|
| `/statistics/data_collection` (dataset name, unit cell, ...) | 401 without a token |
| `/result/scan` (dataset name, cell of a grid scan / rotation) | 401 without a token |
| `/image_buffer/start.cbor`, `/image_buffer/image.cbor`, `/image_buffer/image.jpeg`, `/image_buffer/image.tiff` (the images and the start message) | 401 without a token |
| `/preview/plot`, `/preview/plot.bin` (per-image plots, unit cell) | 401 without a token |
| `/rugnux/status` (live rugnux run of the collection: cell, space group, results) | 401 without a token |
| `/rugnux/model.cif`, `/rugnux/map.ccp4` (the model placed by the live run and its maps) | 401 without a token |
| `/statistics` (the aggregate the web UI polls) | 200, but the `measurement` block is omitted |
| everything else (`/status`, `/config/*`, `/start`, `/cancel`, masks, pedestal, ...) | open |

**Clients.**

- *jfjoch_viewer* - the token field of **File ▸ Open HTTP** (password echo), the
  `JUNGFRAUJOCH_HTTP_TOKEN` environment variable, or D-Bus (`LoadFile(url, image, sum, token)` /
  `SetHttpToken(token)`); the dialog overrides both. A 401 clears the display and puts a note on
  the status bar - no dialog, since a changed dataset is the normal reason.
- *Web frontend* - the key button in the top bar; the token lives in the tab's `sessionStorage`
  and is sent with the protected calls only. The start form has a field for the tokens of a new run.
- *Python client* - `Configuration(host=..., access_token="<token>")`.
- *Anything else* - `curl -H "Authorization: Bearer <token>" ...`.

**What it does not do.** The broker still speaks plain HTTP, so the token crosses the network in
clear unless a TLS reverse proxy fronts the broker (§1); on a facility network this raises the bar
from "type the IP" to "capture packets", which is the aim. It does not authenticate users or
control, does not touch the ZeroMQ streams (issue #3), and `/status`'s free-text `message` may
still quote a path. Datasets of different users within one session are separated by their tokens
alone; there is no long-lived login.
