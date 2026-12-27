# OpenAPI Python client

The broker's REST API has a generated Python client, published on PyPI as
[`jfjoch-client`](https://pypi.org/project/jfjoch-client/) and regenerated from
`broker/jfjoch_api.yaml` by `update_version.sh` — the YAML is the single source of truth
(see [OpenAPI](OPENAPI.md)).

- [Client README](python_client/README.md) — installation, quick start, and the index of every
  endpoint and model.
- [DefaultApi](python_client/docs/DefaultApi.md) — the full endpoint reference, with a generated
  example per call.

A protected dataset (one started with `tokens`) is read with the token as the client's bearer
credential:

```python
import jfjoch_client
api = jfjoch_client.DefaultApi(jfjoch_client.ApiClient(
    jfjoch_client.Configuration(host="http://localhost:5232", access_token="<token>")))
api.start_post(jfjoch_client.DatasetSettings(..., tokens=["<token>"]))
api.statistics_data_collection_get()   # sends Authorization: Bearer <token>
```

The per-model pages are generated as well and are linked from the two pages above. They are built
with the site but kept out of the navigation sidebar on purpose — sixty generated reference pages
would otherwise be most of it.

## Asyncio client

For asyncio code the same API is generated a second time as `jfjoch-client-async` (import
`jfjoch_client_async`), on [httpx2](https://github.com/pydantic/httpx2) - Pydantic's maintained
continuation of httpx. Every endpoint is a coroutine; the endpoints, models and their names are
the ones of `jfjoch-client`, so the reference pages above apply. It needs Python 3.11 or newer.

A release uploads it to the Gitea package index, and to pypi.org as well if CI's PyPI token can
create the new project there. From the Gitea index (dependencies still come from pypi.org):

```
pip install --extra-index-url https://gitea.psi.ch/api/packages/mx/pypi/simple/ jfjoch-client-async
```

or from the wheel that CI builds on every push (the `python-clients` artefact of the
"Generate python client" job), or build it yourself with `bash gen_python_client.sh`, which puts
both clients' wheels in `dist/`.

```python
import asyncio
import jfjoch_client_async as jc

async def main():
    async with jc.ApiClient(jc.Configuration(host="http://localhost:5232")) as client:
        api = jc.DefaultApi(client)
        status, version = await asyncio.gather(api.status_get(), api.version_get())
        print(version, status.state)
        instrument = await api.config_instrument_get()
        await api.config_instrument_put(instrument.model_copy(update={"instrument_name": "X06SA"}))

asyncio.run(main())
```

Errors are raised as `jfjoch_client_async.rest.ApiException` (with `.status`), exactly as in the
synchronous client.

```{toctree}
:hidden:
:glob:

python_client/README
python_client/docs/*
```
