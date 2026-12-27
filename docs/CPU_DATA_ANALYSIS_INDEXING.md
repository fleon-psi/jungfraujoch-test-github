# Data analysis: indexing and geometry (§4–§7)

Part of the [CPU/GPU data-analysis reference](CPU_DATA_ANALYSIS.md); the section numbers are continuous across its parts. The programs and papers behind each section's methods are credited in [Acknowledgements](ACKNOWLEDGEMENT.md#crystallographic-methods-adopted-from-other-packages).

```{contents} On this page
:local:
:depth: 2
```


## 4. Indexing overview

Indexing maps observed reciprocal-space vectors $\mathbf{s}_i$ to a lattice such that:
$
\mathbf{s}_i \approx h_i\mathbf{a}^* + k_i\mathbf{b}^* + l_i\mathbf{c}^*,
$
with integer $(h_i,k_i,l_i)$.

Jungfraujoch supports two complementary indexing strategies:

1. **FFT-based indexing** (Rossmann-type): does not require an a priori unit cell; suitable for unknown samples.
2. **Fast-feedback indexing** (TORO-like): requires an approximate unit cell; optimized for speed and feedback (§4.3).

Both feed into a common robust refinement/selection stage which maximizes the number of inliers under an indexing tolerance, and which can return **more than one lattice** per image (multi-lattice indexing; see §5.4).

### 4.1 Indexed-spot decision (inlier test)

Given a trial lattice with direct basis vectors $\mathbf{a},\mathbf{b},\mathbf{c}$ (used here as reciprocal-space dot-test vectors), fractional indices are estimated by:
$
h_f = \mathbf{s}\cdot\mathbf{a},\quad
k_f = \mathbf{s}\cdot\mathbf{b},\quad
l_f = \mathbf{s}\cdot\mathbf{c}.
$
Let $(h,k,l)=(\mathrm{round}(h_f),\mathrm{round}(k_f),\mathrm{round}(l_f))$ and define the fractional residual:
$
\delta^2 = (h_f-h)^2 + (k_f-k)^2 + (l_f-l)^2.
$
A spot is indexed if $\delta^2 < \tau^2$, where $\tau$ is the configured tolerance.

For indexed spots, the reciprocal lattice point $\mathbf{p} = h\mathbf{a}^*+k\mathbf{b}^*+l\mathbf{c}^*$ is used to compute $\Delta_\mathrm{Ewald}(\mathbf{p})$ (stored as a diagnostic and later used in profile-radius estimation).

A frame is taken to be this crystal's when at least a fraction $g = 0.20$ of its in-resolution, non-ice spots index. On rotation data that decision is what admits the frame to integration, so its denominator matters: every spot handed to it that is not a reflection of this crystal argues against the frame. Where it cannot do that job — a lattice whose pooled spots fall below $g$ and which fewer than half the validation frames clear — every frame is integrated instead: the frames that clear $g$ are then only the upper tail of the same sparse population, not the frames the crystal was in, and admitting them alone would drop most of a sparse sweep.

That test decides a **frame**. Whether a rotation run has a lattice **at all** is decided on the spots instead. A frame count comes from serial crystallography, where each image is its own experiment; a rotation sweep is one crystal and one orientation matrix, its frames are not independent of each other, and what such a count mostly measures is how many spots happen to land on a frame — a sweep carrying four spots an image cannot reach a six-spot bar on three frames in four however right the lattice is. The refusal therefore compares the fraction of *all* spots in the sampled frames that the lattice explains against what the same lattice explains when each frame's spots are put at **another frame's angle**: same lattice, same spots, same detector, same refinement, with only the claim that these spots were seen at *these* angles removed. That difference is the evidence, and it carries no spots-per-frame number anywhere, so nothing has to be chosen for a crystal that diffracts weakly. Measured over a hundred datasets (1.0.0-rc.169) the permuted level never exceeds 2.6 % and the smallest true margin is seventeen points. `--min-indexed-spots` (default 6, floor 4 — four is where a lattice stops being fitted by any three spots) still sets the reported indexing rate and the count the first pass *ranks* candidate lattices by; every rescue and every arbiter still counts frames.

### 4.2 The spot budget

Only the strongest `--max-spots` spots of an image are kept (`FilterSpotsByCount`), and that budget therefore sets the denominator above. Detections are not all reflections — background structure, unlisted ice and detector artefacts are found too — so a budget deeper than an image's reflections makes the test above a measurement of the background rather than of the crystal, and a *larger* budget can integrate *fewer* images.

rugnux measures the budget instead of fixing it. With the sweep's lattice in hand, the first pass tallies the spots of a sample of frames by their rank in the intensity-ordered list: how many images carried a spot at that rank, and on how many of them it indexed. Weighting each indexed spot by $1-g$ and each unindexed one by $-g$ — the same weighting the frame test applies to the list as a whole — the running sum over ranks

$$ E(N) = n_\mathrm{indexed}(N) - g\, n_\mathrm{counted}(N) $$

rises exactly while the spots at that depth lie on the lattice more often than $g$, and falls after. The budget is $\arg\max_N E(N)$. Its meaning is "as deep into the list as the image is still showing reflections of this crystal": deeper spots cannot help the frame test and can only push a frame towards rejection. On crystals whose spot lists are reflections all the way down the maximum is at the end of the list and the budget is unchanged.

The peak has to be one. Under the null — the spots lie on the lattice at the same rate at every depth — $E$ is a driftless random walk in the counted spots, with per-spot variance $g(1-g)$, and the maximum of such a walk is positive whatever the data; an $\arg\max$ taken on its own would shorten every dataset, including one with nothing to shorten. What the budget acts on is the fall from the peak to the end of the list, $E(N^*) - E(L)$, which is the maximum of the same walk read backwards; by the reflection principle its null law is $P(\mathrm{fall} > z\sqrt{g(1-g)T}) = 2(1-\Phi(z))$ over $T$ counted spots in all, so the search over ranks is already accounted for and no further multiple-comparison correction applies. The budget is taken only where the fall clears that bar at $z = 3.29$, one false shortening in a thousand measurements; otherwise the whole list is kept.

### 4.3 Fast-feedback indexing (known unit cell)

The fast-feedback indexer (`ffbidx`, the TORO algorithm of Gasparotto et al. 2024) finds the
orientation of a **given** cell on a single still by brute-force sampling. With the cell vectors
$\mathbf{v}_j$ and the spots $\mathbf{s}_i$, and the per-spot term
$t(d) = \min(\max(d, 0.001), 0.3) + 0.1$ of the distance $d$ to the nearest integer, a sample is
scored $\exp_2\!\big(\tfrac{1}{n}\sum_i \log_2 t(d_i)\big) - 0.1 - n_\mathrm{good}$, lower is better:
the count of near-integer spots dominates, the mean term breaks ties.

1. **Candidate vectors.** For each distinct cell-vector length $L$, each of 32,768 Fibonacci
   directions $\mathbf{u}$ on the half sphere is scored with $d_i = |L\,\mathbf{u}\cdot\mathbf{s}_i -
   \mathrm{rint}(\cdot)|$ and $n_\mathrm{good}$ the spots with $d_i < 0.2$; the best 32 are kept.
2. **Vector refinement.** Each candidate is refined by least squares against the spots within
   0.1, 0.05, 0.025 and 0.01 of its integer projections, in four rounds (at least 6 spots each).
3. **Cells.** The input cell is mirrored so that one of its vectors lies along a refined candidate
   (and along its negative), then rotated about it at 1,024 angles; each sample scores the three-index
   distance $\sqrt{d_a^2+d_b^2+d_c^2}$ with $n_\mathrm{good}$ the spots below 0.15. This runs for all
   three cell vectors, $3 \times 64 \times 1024$ samples in all, and the best 32 cells go to the
   common refinement of §5.4.

**Centred lattices.** The indexer is given the Niggli-reduced **primitive** cell of the lattice, not the
conventional cell of a centred space group ($A$, $B$, $C$, $I$, $F$, $R$), and every lattice it finds is put
back into the given conventional cell by the integer matrix between the two, so everything downstream sees the
conventional basis. Given the conventional cell, the scoring above and the indexed-spot count of §5.4 work on
the primitive lattice of that cell, 2-4 times denser than the crystal's, and a wrong orientation that fits only
the extra nodes scores as well as the true one (the obverse and reverse settings of a rhombohedral lattice, or an orientation breaking a $C$, $I$ or
$F$ centring). Every node of
the primitive cell is a possible reflection, so no centring condition is needed in the count. The reduction
matters as well: the plain primitive cell of an elongated $C$ cell has an angle outside the window the
refinement accepts. A primitive space group and a cell given without a space group are used as given; the FFT indexers
are not concerned.

The algorithm has two implementations with the same samples, scores and output: the GPU library
(CUDA builds, when a GPU is visible) and an in-tree CPU port (`FFBIDXIndexerCPU`), which is used on
machines without a GPU, under `--no-gpu`, and in builds without CUDA. The CPU port scores a block of
samples against one spot at a time so the inner loop runs over samples and vectorises, and in step 3
separates the rotation about the candidate out of the per-spot terms, leaving four multiply-adds per
sample and spot. Each frame is indexed on one thread; the frames run in parallel. The two
implementations agree to rounding, not to the bit, so two near-equal samples can come out in either
order.

### 4.4 Stills from rotation wedges: a frame started from its neighbour

Frames of rotation wedges processed as stills (`--force-still`) are each indexed on their own, and the late,
weak frames of a wedge often do not index alone. They are still frames of the crystal their neighbours
indexed, turned by the spindle. So the frames of a wedge are analysed together, in order, and a frame that
did not index is analysed again from its nearest indexed neighbour's lattice in the same wedge, turned by the
spindle through the angle between them; it is refined and accepted from there exactly as a lattice the
indexer found (the same refinement and the same indexed-spot test, §4.1). A frame indexed this way seeds the
ones after it. The sense in which the file's spindle turns is voted on the wedge's consecutive indexed
frames. Wedges come from the data - each input, and within one where the angle goes back or a frame is
missing - so stills that never turned (XFEL, serial) have none and each frame is indexed on its own.

---

## 5. FFT indexing (unknown unit cell)

FFT indexing follows the classical approach of Steller, Bolotovsky & Rossmann (1997), the one-dimensional form of the Fourier-transform indexing proposed by Bricogne (1986): detect dominant periodicities by projecting reciprocal-space points onto many directions and Fourier transforming the resulting 1D histograms.

### 5.1 Directional projections and histograms

Choose a set of unit vectors $\{\mathbf{u}_d\}$ on a half-sphere (a near-uniform distribution generated via a golden-angle construction). For each direction $d$, form a histogram in the scalar projection:
$
t_{id} = \left|\mathbf{u}_d\cdot \mathbf{s}_i\right|.
$

Bin width is chosen approximately as:
$
\Delta t \approx \frac{1}{2 L_\mathrm{max}},
$
where $L_\mathrm{max}$ is the maximum expected real-space unit-cell edge (Å). The histogram extent is tied to the maximum $q$ used (set by a high-resolution cutoff for indexing).

### 5.2 FFT peak picking and candidate vectors

For each direction, the FFT magnitude spectrum is computed; peaks correspond to periodicities along $\mathbf{u}_d$. Each direction yields a candidate real-space length $L$ chosen **not** by raw magnitude but by **maximum prominence above a running-mean local background** (subtracting the broad low-frequency envelope that otherwise dominates on weak or pink-beam frames), subject to $L\ge L_\mathrm{min}$.

The running-mean background window keeps a **constant width** and is slid inward at the ends of the spectrum rather than truncated there, so a peak within half a window of either end — which is where the longest cells sit — is judged against as much background as any other. Both window bounds stay monotonically non-decreasing in the bin index, so the GPU kernel's running sum is still valid.

The longest basis vector the transform can return is `fft_max_unit_cell_A`, since the histogram is sized from it and its last usable bin *is* that length; the shortest is `fft_min_unit_cell_A` (`rugnux --fft-min-unit-cell`, default 10 Å), below which a candidate is discarded. The defaults are 500 Å and 10 Å, the maximum may be set up to 1200 Å, and a reference cell given with `-C` moves **both** bounds on its own — up to reach a long axis, down to admit a small-molecule cell — since a cell the search cannot represent cannot be found by it. A de-novo rotation run asks the long end a second time as a **long-axis hypothesis**: the detector separates the rows of an axis of length $L$ while their spacing near the beam, $D\lambda/L$, exceeds the measured spot width, so wherever $D\lambda/(p\,r_{80})$ ($p$ the pixel size, $r_{80}$ the pre-scan's spot width) exceeds the standard bound, a coarse search (3.5 Å histogram) to that length, at most 1200 Å, offers its lattices. Each is re-indexed at full resolution with its cell as the reference, and the one putting the largest share of the pooled validation spots on itself beyond chance replaces the standing lattice where that share is significantly larger (the pooled-spot comparison the first pass uses for every competing lattice) — except an exact superlattice of the standing cell, for which the pooled count is biased and which is left to the supercell probe of the merge. It is asked of every such run, whatever the standing pass indexed: a wrong axis along a fine row still indexes most frames.

Candidate vectors are $\mathbf{v}_d = L_d\,\mathbf{u}_d$.

A collinearity filter removes nearly parallel vectors (e.g. within 5°) and attempts to resolve harmonic ambiguity: shorter “fundamental” vectors may be preferred over longer harmonics if their peak magnitude is sufficiently strong relative to the dominant peak.

**Rows shorter than the floor (rotation).** The per-direction peak search starts at $L_\mathrm{min}$, so a lattice row whose repeat is shorter — common in small molecules, absent in proteins — is reported at a multiple of itself past the floor, and a cell built from such rows is an exact integer supercell of the true one. The spots can tell a row from its multiple where the histogram cannot: summed at the row's own length every spot is in phase whichever of the two it is, but at a whole fraction $L/k$ of it only the spots of a lattice whose row that fraction is stay in phase. So on a rotation run every shortlisted row reported within $3L_\mathrm{min}$ is asked, by a direct sum over the accumulated spots, at each $L/k$ between 3 Å (the minimum cell of DIALS' fft3d) and the floor, and the shortest fraction that keeps at least half the row's amplitude replaces it. The cells of these rows are reduced and refined **beside** the standard ones, not instead of them, and ranked with them (§5.4): where a cell and its supercell index alike, the smaller is kept. Stills keep the standard search.

### 5.3 Lattice reduction and cell candidates

Triples of candidate vectors are combined to form candidate bases $(\mathbf{A},\mathbf{B},\mathbf{C})$, each reduced to its **Niggli-reduced cell** (Gruber-vector reduction) before comparison, and filtered by allowed length and angle ranges. Two passes are run: a standard pass forms shortest-vector triples from the ~30 strongest filtered directions; if the best cell then indexes fewer than half the spots, a **widened fallback** anchors the two shortest axes and lets the third range over up to ~60 candidate vectors (deduplicated by Niggli cell), catching large, elongated or superstructure cells the first pass misses.

A triple whose three vectors are **coplanar** is rejected before refinement. The length and angle filters cannot see it — any flat combination satisfies them — and a cell that flat has a metric determinant small enough for `float` to get its *sign* wrong, after which the guard against a negative argument to the square root places $\mathbf{c}$ in the $\mathbf{a}$-$\mathbf{b}$ plane, the reciprocal volume diverges and the solver reports a not-a-number Jacobian. The test is the volume fraction $|V|/(|\mathbf{a}||\mathbf{b}||\mathbf{c}|)$, which must reach 0.02 — about 1.1° off flat, well below the flattest genuine candidate observed and far above where `float` loses the sign — and it is applied both where triples are produced and at the optimizer's entry points.

A shortlist **confined to one plane** cannot close a cell at all, and the row it is missing is the plane normal. That is detected from the eigenvalue ratio of the shortlisted directions' scatter matrix, and one further transform is then spent with the same direction count inside a narrow cap about the normal. More directions do not substitute for it: at the exact true direction a very long axis can still rank far below the shortlist cut, so for **this** rescue the obstacle is the ranking rather than the sampling, and a denser grid costs several times the device memory for the same answer.

**Long axes.** A direction off a real-space axis of length $a$ by an angle $\theta$ smears each projected lattice plane by about $\theta/d$ in the projection for a spot at spacing $d$, so the planes (spacing $1/a$) stay in phase only while $\theta \lesssim d/(2a)$. On the global grid of 16384 directions an axis lies on average about 0.43° from the nearest direction, and rarely more than 0.65°. For an axis of a few hundred Å the high-resolution spots are then out of phase and its peak rests on the low-resolution spots: it is weaker than the peak of a short axis, not absent. Three steps cover this. Where the shortlisted directions lie in one plane, one more transform is spent in a narrow cap about the plane normal (above), which samples it about thirty times more finely. Where the detector separates the rows of an axis longer than the standard 500 Å bound, a second search to that length, at most 1200 Å, offers its lattices (§5.2). And every candidate is refined and scored on the spots it indexes (§5.4), so a sub-cell competes with the full cell on evidence. The public test data include sixteen datasets with an axis between 320 and about 700 Å ([test data](EXTERNAL_TEST_DATA.md)). An axis the detector cannot resolve, or one beyond 1200 Å, is outside the search; the run then reports a sub-cell or a harmonic, and a cell at a half or a third of the expected axis should be read that way.

### 5.4 Robust refinement and best-cell selection

Candidate bases are refined against observed spots using an iterative inlier‑focused least‑squares procedure (trimmed/contracting threshold). Candidates are then ranked:
1. more indexed spots wins — **unless** two candidates index within ~10 % of each other, in which case
2. the **smaller-volume** cell is preferred (when the volumes differ by more than ~5 %), avoiding a doubled supercell, then
3. the smaller refinement score, then the spot count again.

Selection is **not limited to a single lattice**: after the best cell is accepted, further lattices are added as separate crystals provided fewer than ~40 % of their indexed spots overlap an already-accepted lattice (up to two extra by default), so split or multi-lattice crystals are indexed rather than discarded.

A candidate dropped only for its overlap with a lattice that **contains** it or is contained by it — an integer supercell or sub-cell, the rows of the larger cell integer combinations of the smaller's — is kept nonetheless, after every cell the test accepts: that overlap is total by construction and says nothing about which of the two is the crystal's. The rotation indexer refines these too and may choose one (a sub-cell that indexes as well, §5.2); the integer supercells of the cell it chooses are carried with it, so that the twin-composite test of the first pass, which asks whether a cell is the coincidence lattice of two twin domains, can also be asked of them when the search has offered a domain's own cell. Kept cells are never taken as extra crystals: those must share the first lattice's metric.

An optional reference unit cell (if supplied) restricts acceptance to cells within a relative distance tolerance in edge lengths (permutation-invariant).

### 5.5 Spindle alignment: the part of the blind cone symmetry cannot repair

A sweep about the spindle $\hat{\mathbf{e}}$ never brings a reciprocal point closer than
$\theta_\mathrm{max}=\arcsin(\lambda/2d)$ to the axis onto the Ewald sphere, so a double cone of
half-angle $\theta_\mathrm{max}$ is missing from every resolution shell — each shell losing its own
$1-\cos\theta(d)$ — however long the sweep runs. Crystal symmetry normally repairs that loss by
mapping the cone onto measured territory. It fails to when a symmetry axis lies inside the cone (the
cone maps onto itself) — and, for a **2-fold**, equally when the axis is perpendicular to the
spindle, because the diad carries the cone onto its opposite lobe, which the sweep leaves just as
unmeasured. Friedel never helps: the cone is double-sided. The loss is a coherent cap rather than a
scatter of absences, so it costs a map more than the same percentage lost at random.

The per-image score asks how much of that cone the frame's own orientation makes unrecoverable.
The crystal's short lattice rows are read off the FFT row shortlist of §5.2 (a symmetry axis is
always a lattice row, and usually among the short ones), and each plausible direction is scored as
if it carried a lone 2-fold:

$$ \text{spindle blind fraction} = \frac{2}{\pi}\left(\arccos x - x\sqrt{1-x^{2}}\right),
\qquad x = \min(\beta,\,90^\circ-\beta)\,/\,\theta_\mathrm{max}, $$

where $\beta$ is the direction's miss-angle from the spindle. The **fold** of $\beta$ about
$45^\circ$ is the diad geometry above: both ends of the range are the bad case, and the closed form
reproduces a Monte Carlo of the true double-cone self-overlap to 0.004 at
$\theta_\mathrm{max}=15^\circ$ and 0.008 at $25^\circ$ (past $45^\circ$ it under-reports, by 0.05
at $50^\circ$). $\theta_\mathrm{max}$ is taken from the **geometric** resolution of the setup — the
detector corner at the recorded distance and wavelength — an upper bound on any sweep collected
without moving the detector; the still's own spot resolution would understate the cone on exactly the
weak frames that mislead. The worst direction wins, and the directions scored are the strong
in-window rows **and the normals of their pairs** — the normal to two lattice rows is itself a
reciprocal-lattice row and a symmetry axis is parallel in both bases, so a lone 2-fold on an axis far
beyond the length window (a long monoclinic unique axis) is still seen by direction.
Nothing about the goniometer enters: the number describes the problem and leaves the remedy —
a second sweep, a reorientation — to the beamline.

**This is a worst-case bound under an assumption of no symmetry, not an estimate.** A still cannot
know the point group, so the nearest plausible row is scored as a lone 2-fold. An axis of order
$\geq 3$ perpendicular to the spindle in fact **fully repairs** the cone (measured unrepaired
fraction 0.000 for orders 3, 4 and 6, against 1.000 for a diad), which a still cannot see, so the
bound is deliberately pessimistic on higher-symmetry crystals — that is the intended trade, because
the number exists as a **trigger** for beamline automation, not as a physical quantity a user
interprets.

**Trigger states.** The stored quantity is the continuous score; automation reads it through three
fixed states with nothing to tune (`SpindleTrigger` in `SpindleBlindFraction.h`): **engage** at
score ≥ 0.5, **don't engage** below, and **cannot say** when there is no value at all — too few
spots, no shortlist, the consistency guard refused, the path never computed one. **Automation must
treat CANNOT SAY as ENGAGE**: the error costs are asymmetric — a false negative is unrecoverable
(one sweep is collected and the data stay short forever) while a false positive costs minutes of
beamtime. Every transport keeps absence distinguishable from a measured zero (an absent CBOR key, a
NaN in the HDF5 arrays, an absent optional after read-back). The 0.5 threshold is geometry, not
tuning: the score is monotone in the folded miss-angle, so a threshold is a fold-angle gate, and 0.5
gates at $\min(\beta,90^\circ-\beta) \le 0.404\,\theta_\mathrm{max}$; engaging on any overlap at
all would gate at the cone edge, whose perpendicular band alone spans $\sin\theta_\mathrm{max}$ of
orientation space per row (26 % at $15^\circ$) and unions over a frame's rows to well over half of
all mountings — a trigger that always fires decides nothing.

**Reach and honest rates.** The score needs 60 spots (calibrated per crystal — 22 independent
mounts — misses triple below it); below that, a frame that still indexed answers from the winning
lattice's shortest rows, and otherwise the state is *cannot say*. Because the bound is pessimistic
by design, it engages on a substantial share of harmless mountings: a single strong row's
perpendicular band alone covers ~11 % of orientation space at the severe level
($\theta_\mathrm{max}=15^\circ$), and the union over a frame's rows and pair normals reaches
roughly a quarter to three quarters of random mountings depending on cone width and row count
(measured 0.74 on a generic triclinic cell at $15^\circ$ via the lattice path). That is accepted:
the cheap error is the extra wedge.

**Offline, the guessing stops.** Once `rugnux` has merged a rotation run it holds the measured
point group and the exact indexed orientation, and the run-level number is computed exactly instead:
the group's proper rotations are applied to the blind double cone in the crystal's actual
orientation, and the fraction of unique reflections no operator can recover is reported as
`SPINDLE_LOST_UNIQUE_FRACTION` in the processing report and `/entry/MX/spindleLostUniqueFraction` in
the master file ([the results report](RUGNUX_REPORT.md)). That number clears or convicts a mounting the per-image
bound can only be pessimistic about: a dihedral crystal with an in-plane diad on the spindle, or any
cubic crystal in any orientation, loses nothing at all.

---

## 6. Bravais lattice / centering inference (“lattice search”)

If the space group is supplied by the user, its lattice constraints are assumed for refinement and subsequent processing.

If not, Jungfraujoch attempts to infer the most plausible Bravais lattice type from the metric tensor after Niggli reduction:

1. **Niggli reduction** is performed to obtain a reduced cell in $G^6$ representation (Gruber vector).
2. The reduced cell is compared against a list of Niggli classes corresponding to Bravais lattices and centerings.
3. The highest-symmetry class that matches within tolerances is selected (relative metric tolerance and angular tolerance). The list is walked in order of decreasing symmetry and the first class that fits is taken, so a class that only just fits can pre-empt a lower-symmetry one that fits exactly.

The output includes:
- a conventional cell,
- crystal system (triclinic, monoclinic, …),
- centering symbol (one of $P, C, I, F, R$; the $A/B$ variants are not emitted here — they are handled only later as prediction absences, §8.4).

This stage provides centering information used for systematic absences in prediction (§8.4) and for reporting.

**A metric symmetry has to earn itself.** The class is chosen from the *unrefined* candidate against a fixed angular tolerance (3°), so a lattice that is pseudo-symmetric to a few tenths of a degree is promoted a class too far — and the constraint then snaps a real angle to the ideal one, which throws nearly every reflection of every frame outside tolerance. A more accurate candidate is more likely to be promoted, not less: a run escapes the promotion only when the raw candidate misses the tolerance window.

The lookup can also land *short*: near the Niggli type-I/type-II boundary the character is decided by the last digits of the refined cell, and the class it names caps which point groups the space-group search enumerates. The metric-symmetry re-ask of §13.1 covers this — rotations the named class has no room for are put to the intensities directly, and where the metric group exceeds the class's holohedry the merge is reindexed into the metric cell and the search re-run there.

The rotation first pass refines the **twelve** best candidate lattices. The pre-refinement indexed fraction is an unreliable ranking, so a correct cell can sit below several degenerate ones and never be refined at all.

For rotation data the first pass therefore refines the constrained cell *and* an unconstrained (triclinic) one from the same spots — which it finds itself, over a sample spread across the first part of the sweep (the part the geometry pre-pass integrates), rather than reading what the acquisition wrote — and settles the two on how many of a fixed set of validation frames each actually indexes. The bar is a clear majority, not a margin. An unconstrained refinement holds no cell parameter fixed, so it can only index at least as many frames as the constrained one, and on genuine symmetry it indexes a few more — a percentage margin therefore demotes real lattices. Only a constrained cell that fails outright while its unconstrained cell works distinguishes a false promotion. The intensities settle the space group later regardless (§13).

A further hypothesis is weighed at the same point, by default. Where two first-pass answers
have primitive volumes in a small integer ratio (2–4×) and the larger lattice contains the smaller, the
frame count cannot decide between them in either direction — a spurious axis multiple indexes every
frame its true sub-cell does, and no count of spots can settle the pair either: the larger lattice fits
every spot at least as well, whatever the crystal, so it even indexes *more* frames where the
reflections of other grains in the beam lie on the same rings and its denser lattice catches them.
Where the larger cell indexes more frames it is put to the question the count only nominates for, the
dropped-node test below: do the nodes the smaller cell drops hold pooled validation spots beyond what a
wrong spindle angle puts there? A larger cell whose extra nodes hold spots has earned them and wins; one
that comes down to the smaller lattice is explained as well by the smaller cell. The pass otherwise keeps
the **smaller** cell, whichever scheme found it (between two fits of that one lattice the frame count is
a fair judge, and the better fit is taken), and the larger one is decided where it can be, on integrated
intensities: integrated on
the smaller cell, the reflections an index-2 multiple adds are one of the supercell probe's half-integer
classes, read against the six others as their null (see the
[report](RUGNUX_REPORT.md#index-2-superstructure)), and the doubled-cell hypothesis merges the larger
cell where that class grows to a quarter of the lattice's intensity or is part of the lattice (one that
only rocks like a Bragg reflection is reported, not merged: it cannot adopt the larger cell), and
adopts it where its mean grows to that quarter and the doubled cell is one this run's indexing found or
one pseudo-translation explains the class, or where it holds a quarter of the lattice's intensity at every
resolution. An index-3 or index-4 pair is kept at its smaller cell and is not tested. A row shorter than the 10 Å
floor of §5.2 needs no hypothesis of its own: the search offers its cell directly (§5.2).

The reverse is also tried on every rotation first pass, because the FFT can only offer the cells its peaks
build: two lattices seen together - a twin domain, a second crystal - build the cell that contains both, which
indexes every spot of either and so wins every frame count, and the true cell is then never offered. The
standing cell's sub-lattices of index 2, 3, 5 and 7, in its own orientation, are scored on the validation
frames, and one is adopted where the standing cell's extra nodes - the ones the sub-lattice drops - hold no
spots of their own beyond what a wrong spindle angle would put there, and the sub-lattice still indexes a
majority of the frames. The share of the dropped nodes is read off that null itself - the displaced-angle
spots fall on them as often as they are within the sweep's reach - and a sub-lattice is adopted only where
the standing cell's own spots, had the dropped nodes been its, would have put more there than chance:
nodes the sweep cannot see (an axis split below the resolution, a layer a thin wedge never crosses) are
empty under either cell and decide nothing, so a thin wedge is not halved for them. It is asked again of
each sub-lattice adopted, so a cell doubled along several axes
comes down to the true one a halving at a time; a real superstructure keeps its cell, because the class it
adds holds reflections.

**A near tie is decided on every frame - from the start offline, late on a live run.** A run on a
stored file has the whole sweep from the start, so its first pass decides each near tie that later
frames could tip (the lattice, the indexing path, the beam centre, the spot-finding settings) on
validation frames from the whole sweep at once, with nothing to check again. A live run - one following
a collection that is still being written (the broker's live mode, or `--simulate-live` on a
stored file) - cannot wait for frames that do not exist yet: its first pass decides on validation
frames from the start of the sweep, so it can act at once. Where one of those decisions was a near tie,
the pass is run again once every frame is in, on a copy of the run taken as it began and deciding on
the rest of the sweep too, and only where that re-check ends elsewhere is the whole run made again with
every near tie decided late; a run that found no lattice after carrying a near tie is made again
likewise. Where the run made again finds no lattice at all, the lattice the early decision found -
validated against chance on the pooled spots - stands: a near tie the rest of the sweep overturns says
the early lattice may not be the best one, not that there is none. Both give the answer that deciding
late throughout gives; the live run pays for it with the
re-checks, about a second each. The checks taken on the
pre-pass frames - the geometry walk's refits, the metric-symmetry arm and the pre-pass spot-crowding count - stay on those frames
in both modes, and their near ties are re-checked once every frame is in on both.

A lattice is promoted to a centred or higher class on its metric alone, and the geometry and
integration are then held to that class. Where the space-group search afterwards adopts a group that
holds the metric to less than that class does - P 1 on any constrained lattice, a monoclinic group on
a lattice held orthorhombic (beta kept at 90), an orthorhombic one on a lattice held tetragonal (a = b
kept) - the constraint has nothing left behind it, so a stored rotation run is made once more with the
lattice held triclinic from its first pass (as `-S P1` holds it). That run holds the geometry and the
integration triclinic but not the answer: its space-group search asks the metric's lattice classes as
any run does - the centred-lattice test and the metric re-ask, a centred group in whichever setting
the metric's cell names it (a C2 crystal on an I-centred orthorhombic metric is I 1 2 1 there) - so it
can reach again the group the first run found, and it refines the cell under that group alone. Where
it ends in the same point group, centred where the first was, it is the answer: that group's own
model of the metric. Where it ends in a higher point group, its own search found symmetry the
constrained integration did not show, and it is the answer too. Where it ends lower, or primitive
where the first was centred, it does not reproduce what it was made to free the metric of, and the
run as indexed stands. The merged CC1/2 cannot decide between two merges in two different groups (it
is a weak judge of a metric error anyway).

**A first pass that ends with no usable lattice tries a leaner, shallower one.** A crystal sitting in
a crystalline powder floods the pass with spots that are not its own — many times what a clean crystal
gives — and the FFT then takes its cell out of the
powder shells. So the pass is retried over **how much of each frame it reads**: the strongest 30, 80,
200 or all spots an image, each at the file's resolution and at the resolutions a quarter and a half
of this sample's own spots lie coarser than, with the rings measured in §3.3 set aside where there are
any. The rungs are decided late, on the validation-frame count — the way the rotation-axis sign
already is — and one is adopted only on a win of a sixth of the frames. The same ladder is asked
inside the beam-centre check of §1.4, where a centre that is wrong and a spot list that is too deep
otherwise hide each other.

A rung whose cell is an axis multiple of another rung's is not judged on its spots either: the ladder
takes its winner, and the class a larger cell would add is read on the integration, as above.

**Note.** In ambiguous or special cases, forcing space group to $P1$ (no symmetry assumptions) is recommended.

---

## 7. Geometry and lattice refinement

Refinement adjusts experimental geometry and crystal parameters to minimize discrepancies between observed spot reciprocal vectors and those predicted by a lattice model with integer indices.

### 7.1 Parameterization

The refinement jointly optimizes, depending on mode and constraints:

- beam center $(x_\mathrm{beam}, y_\mathrm{beam})$,
- detector distance $D$,
- detector tilt angles (two-angle model; third rotation often held at 0),
- rotation axis direction (for rotation datasets),
- crystal orientation (a global rotation),
- unit-cell parameters, with constraints determined by inferred crystal system.

The detector distance is not refined against one crystal's spots at all: the positional residual leaves it degenerate with the cell scale, so it is fitted elsewhere - by the rotation post-refinement, which frees it alongside the whole crystal and adds the distance-independent rocking-angle residual that breaks the degeneracy, and by the stills `--refine-geometry` bundle. Per image, the beam centre and the crystal orientation are refined, and the unit cell as well for stills. The first-pass rotation indexing refines the detector tilt and the rotation-axis direction too, against the spots accumulated across the sweep; everywhere else both are held fixed, because on a single crystal a tilt is absorbed almost exactly by the crystal orientation - except in the rotation post-refinement, where the rocking angles hold the orientation and the tilt is asked as a hypothesis (below). A lighter **orientation-only** mode refines just the crystal orientation, for stills whose geometry is already trusted. It carries a weak small-rotation prior penalising the whole angle-axis vector (all three components, at a low weight); what it is there for is the poorly-determined out-of-plane component, which is the one the data barely constrain.

For higher symmetries, constraints are enforced, e.g.
- cubic: $a=b=c,\ \alpha=\beta=\gamma=90^\circ$,
- tetragonal: $a=b$,
- hexagonal: $a=b,\ \gamma=120^\circ$,
- monoclinic (unique axis $b$): $\alpha=\gamma=90^\circ$, $\beta$ refined.

### 7.2 Residuals and objective

For each indexed spot assigned integer $(h,k,l)$, compute:

- observed reciprocal vector $\mathbf{s}_\mathrm{obs}$ from its detector position and current geometry,
- predicted reciprocal vector $\mathbf{s}_\mathrm{pred}(h,k,l;\ \text{lattice params})$.

Residual is:
$
\mathbf{r} = \mathbf{s}_\mathrm{obs} - \mathbf{s}_\mathrm{pred}.
$

A non-linear least squares solver minimizes $\sum \|\mathbf{r}\|^2$ over all selected inlier spots.

### 7.3 Rotation datasets: bringing observations to a common reference frame

For oscillation/rotation data, each image corresponds to a rotation angle $\phi$ about an axis $\mathbf{m}_2$. Observed reciprocal vectors are rotated “back to start” so that all images are refined in a single reference crystal frame:
$
\mathbf{s}_\mathrm{obs,ref} = R(\phi)\,\mathbf{s}_\mathrm{obs},
$
where $R(\phi)$ is the rotation by $+\phi$ about the goniometer axis **as stored in the file**. The sign is a convention and it is load-bearing: rotating the observations forward by $+\phi$ means the crystal itself turns by $-\phi$ about that stored axis, i.e. $R(\phi)$ is the *inverse* of the crystal's own rotation from the reference orientation to frame $\phi$. The same convention is why the unmerged-MTZ batch headers and the XDS geometry echo carry the axis **negated** relative to the input file ([Rugnux ▸ the unmerged export](RUGNUX_INTEGRATION.md#the-unmerged-export)) — a reimplementation that takes $R(\phi)$ as the crystal rotation must use $R(-\phi)$ here instead. The angle $\phi$ is taken at the centre of each frame's oscillation (the frame angle plus half the oscillation width).

### 7.4 Multi-stage tightening of inlier tolerance

Refinement is performed in stages with decreasing acceptance tolerance for including reflections (three stages, indexing tolerance $0.3\to0.2\to0.1$), which stabilizes convergence when starting from imperfect indexing and approximate geometry.

The loose first stage necessarily admits some spots that are not reflections of this lattice — the fraction of *randomly* placed spots inside a fractional-Miller tolerance $t$ is $\tfrac{4}{3}\pi t^3$, i.e. 11 % at $t=0.3$ — and an unweighted fit lets them pull the orientation. Each residual is therefore weighted by how strong its spot is **for its resolution**: the frame's spots are cut into equal-count resolution shells and each intensity is divided by its shell median, mapped to $w^2=r/(1+r)$. The shell normalisation is what makes this safe — genuine high-resolution spots are legitimately weaker and carry the cell and distance information, so an un-normalised intensity weight would suppress exactly the spots the fit needs. The weight is a property of the spot and never of the current residual, so it does not depend on how far the geometry is from convergence.

**A rotation frame's refinement is restrained toward the sweep.** A frame is integrated on the orientation and beam centre refined against its own spots, starting from the sweep's geometry. Where the crystal really moves the refined orientation follows it, and integrating on it is what keeps such a sweep together. Where a frame has few or poorly placed spots the same fit can instead jump on its own, by up to a few degrees, which drops strong reflections out of prediction on the frame they peak on. So after the geometry pre-pass, which refines its frames freely, each integrated frame is fitted twice: freely, for the scale $\sigma^2$ of its own weighted misses, and then from the sweep again with a Gaussian prior on how far it moves, minimising $\sum_i w_i^2\|\mathbf{r}_i\|^2/\sigma^2 + \sum_k \theta_k^2/\tau_k^2$ over the orientation and beam-centre shifts $\theta_k$ (the orientation's as the three components of the rotation from the sweep's orientation, so that its width means the same in every direction however the crystal sits in the laboratory). Both fits of such a frame are made with the spindle given, as over a sweep, so the beam centre's component along the spindle - which on a single frame nearly trades against the orientation - carries the same weak restraint toward the start that it carries in the sweep refinement. The widths $\tau$ - one for the orientation, one for the beam centre - are measured once per run on the pre-pass frames, as the root mean square of the seven-frame running median of the free shifts of the frames whose fit succeeded (a frame too sparse to fit keeps the sweep's geometry, which is not a measurement of how far it moves) (the track's smooth part, which a jump on one frame does not reach). The prior is centred on the sweep's orientation in the metric the fit holds the cell to - the frame's free-fit lattice turned to sit closest to the sweep's - and the shifts are measured as rotations from it, so that a sweep lattice with a metric of its own (a free cell a few tenths of a degree off the symmetric one the fit holds) does not count its strain as a shift; and the orientation width is never narrower than the angle by which that best held orientation still misses the sweep lattice's vectors, since that much each frame must be free to turn to fit its own part of the sweep. There is no gate: the data of each frame decide how far it moves, a frame with many well placed spots following a moving crystal and a sparse one staying near the sweep. Each frame is still refined on its own spots, independently of the others. The frames the first pass scores candidate lattices on and the pre-pass keep the free refinement of a single frame, without the spindle form as well as without the prior, so the lattice, the geometry the run refines and every decision the pre-pass takes do not depend on either, and stills are not affected.

**The rotation chain commits its best round, not the round it stops on.** After the winning candidate is selected, the refinement is run again — solve, re-accumulate the reciprocal-space cloud under the refined geometry, solve again — up to twenty times, and the loop stops on a test of the detector-tilt step. The chain is a trajectory and its last point is not always its best one: every solve ends by fitting only the spots inside its **tightest** gate, so a cell with a direction the data barely constrain (which is what a free cell whose metric is near a Bravais class has) can slide along it, pulling a core of spots tighter while the periphery falls out of the fit altogether. No other score sees this: indexed fraction, validation frames, validation spots and the tight-gate count all prefer the overfitted end.

So every round is scored on the **widest** gate — the population the first pass selects on and the last pass does not fit, which makes it the one a converged solve is not optimising — and the best-scoring round is committed. Two conditions keep that from acting on noise. The score is a *count* of spots, so a lead of fewer than $\sqrt{\text{count}}$ of them leaves the last round standing. And the round taken has to be the less distorted lattice as well as the better-fitting one: the lattice search (§6) is re-asked every round to **measure** how far the cell sits from the ideal metric of the class it matches (imposing that class is measured fatal — the snap puts almost everything outside the refinement's own gate), and an earlier round is taken only when it matched the *same* class and sits closer to it. Same class is a precondition and not a precaution: the deviation is a fraction of whichever class's tolerance admitted it, so two classes' deviations are not the same quantity, and a round that matched no class reports zero, which means "nothing was asserted" rather than "undistorted". A chain that has settled scores its rounds within a spot or two of each other and a symmetry-constrained solve holds its distortion at zero throughout, so the rule fires on neither: measured over 914 chains (1.0.0-rc.169), an earlier round scores higher on 44 % of them and the committed round changes on 1 dataset in 54.

**A tilt no mounting can have has to prove itself.** The detector tilt is refined freely because on a sweep whose spots reach far enough in $2\theta$ it is a measurement, and restraining it costs those crystals resolution and ISa. What makes it a measurement is the *keystone* — a tilted plane puts one side of the detector nearer and the other further, so the spots move by an amount that grows with their distance from the beam — and a first pass made of spots reaching a few degrees of $2\theta$ sees a keystone of a pixel or two at most. To such a fit a tilt is a whole-pattern shift the beam centre imitates exactly, its size is whatever the centroids' own systematics happen to prefer, and the value it commits then mispredicts the far corner of the detector by tens of pixels against an integration disc of a few, and the run can lose most of its resolution to it. For a tilt of a few tenths of a degree nothing in the spots says whether it is real — the held-out positional residual, the rocking angles and a re-fit at the header tilt are all equally insignificant on a crystal whose tilt is real and on one whose tilt is the artefact — so below what a mounting can be off square by the fit is trusted: a detector is mounted square to the beam to a fraction of a degree. A chain that has walked more than 1° from the tilt it started at has either measured nothing or found a detector the file misdescribes (a $2\theta$ arm swung out that the file records as square), and at that size the spots *do* tell the two apart, because a real tilt of degrees has a keystone of tens of pixels over the spots the fit is made of and an artefact has none. So the candidate is refined again from where it started with the tilt held there — the beam centre takes the shift the tilt is equivalent to — and the two are judged as the rounds of one chain are, on the spots each indexes inside the wide gate: the walked tilt stands only when it leads by more than the count's own noise. Held, not bounded — a box the fit lands on is the same wrong answer at a smaller size. The log says what the walked tilt would have moved the far corner by and how the two counts came out; where it was refused, the report's `REFINED_DETECTOR_TILT` is the tilt the pass started at and `REFUSED_DETECTOR_TILT` the tilt the fit had walked to.

### 7.5 Rotation geometry post-refinement (two-pass)

The refinement above (§7.2) runs per image against that image's spots. For rotation data an additional **post-refinement** (on by default; `--rotation-no-postrefine` disables it) improves the detector distance, beam centre and crystal cell/axis using **all** frames at once, then re-integrates:

1. **Pass 1** integrates, scales and merges at the header geometry — the first half of the sweep by default, but at least 120° of it, so a sweep up to 120° is pre-passed whole (`--prepass-fraction`, `1` for all of it). The first-pass indexing and the pre-scan have sampled the same part of the sweep, so nothing before pass 2 reads the rest of it - which is what lets a run that follows a collection still being written do all of this while the rest is collected; what pass 1 adds is integrated reflections for the post-refinement below, and half a sweep holds plenty of them while costing half the time. Its merge, post-refinement and smoothed mosaicity describe a sweep of those frames alone.
2. From pass-1's integrated reflections, the crystal and the detector are refined together over all its frames (Ceres, robust loss) in **one joint fit**, against both residuals at once:
   - the **positional** detector↔reciprocal residual at each partial's observed spot, and
   - a distance-independent **Ewald excitation** residual at each reflection's observed rocking centroid $\phi_\mathrm{obs}$.

   Free: the crystal orientation, the unit cell (every parameter the crystal system leaves free, not one overall scale), the goniometer-axis direction, the detector distance and the beam centre. The positional residual on its own *is* degenerate with the cell scale, but the excitation residual does not involve the detector at all, so it fixes the absolute size of the reciprocal lattice and breaks the degeneracy inside the same problem. A cell-scale step followed by a distance step would lose accuracy twice: freeing the whole lattice against a frozen distance absorbs a distortion that is *anisotropic*, which no single scale can undo, and whatever bias is left in that scale goes straight into the distance, which is only ever determined relative to the cell.

   The fit is **cross-validated** on a deterministic split of the *reflections* (an avalanche-mixed $hkl$ hash, not a frame split and not an $h+k+l$ parity, which would collide with a centering condition and leave the held-out half empty): fitted on one half, committed only if it lowers the held-out residual by more than that residual's own noise (the standard errors of the two held-out means combined, the bar a round of the geometry walk has to clear) and its two families agree: the positional residual has to fall by more than its own noise, because the positions are the only evidence of the detector geometry a commit hands the next pass, and the excitation residual must not rise by more than its own noise, because it is the only evidence of the cell scale and the positional values outnumber it about three to one. That noise is the *paired* standard error — both geometries are read on the same held-out reflections, so what a change has to beat is the scatter of the change each reflection sees — and the move stays inside its bounds: every free cell angle within 1° and the beam centre within 15 px of the nearest centre anything already believes.

   The **distance and the cell lengths are bounded one step at a time, not as a whole**: a header is most worth correcting when it is most wrong, and a cap on the entire move could never reach a geometry several per cent out. The one per cent is a **trust region**. The first solve is asked in the wide box around nominal, and a fit that settles within one step commits; a fit that wants more is re-fitted as a *walk* of one-per-cent steps, each seeded where the last arrived and each required to lower the held-out residual, stopping where a step stops paying. A walk that uses every step it is allowed has not settled — it ran out of steps rather than arrived — and is refused as a runaway. A move of more than one step is additionally **ratified by re-indexing at where it arrived**: a second lattice, whose spots bias every cross-validation fold identically, does not index better at the new geometry, and a real distance error does.

   The geometry the run commits is re-fitted on all the reflections once the held-out half has approved it — a walk from where it arrived, one step wide; everything else from nominal in the wide box — and the bounds are asked again of that fit rather than only of the half that earned it. A move outside them leaves the geometry at nominal, as every other refusal does, and the refusal says so in the report (`POSTREFINE_REFUSED`, with what the fit wanted) rather than passing silently.

   **The detector tilt is a hypothesis too.** To first order a tilt moves every spot as a beam shift does, and its component along the spindle as a crystal rotation does, which is why the first-pass fit — which co-refines the orientation — restrains that component to what it was handed. Only to first order: a tilted plane also draws the pattern as a *keystone* (spots across the spindle pulled in by the square of their distance from the beam, spots along it sheared by the product of the two), which neither the beam nor the crystal can draw, and here, with the rocking angles holding the orientation, the tilt is measurable. So once the distance is decided, the chosen fit (tilt held where the pass had it) is solved again with both tilt angles free, and the free tilt is adopted on the commit gate's own test against the held one on the same held-out reflections: the positions have to fall by more than twice their paired noise (the commit gate asks for once) and the rocking angles must not rise by more than theirs - and it is a candidate only where the commit's bounds (below) would take it: a free tilt they refuse would send the run back to its header geometry and take the held fit's beam with it. Everything after — the walk, the all-data re-fit, the bounds (the beam bound is asked of the direct beam the tilt puts on the detector) — then carries the tilt, and the next pass integrates at it.

   **Whether the data determine the distance at all is asked, not assumed.** At a detector far enough away that no reflection reaches more than a few degrees of $2\theta$, a longer distance and a larger cell move every spot the same way to first order — the difference is of order $\sin^2\theta$ of the spot's own position, about 0.4 px rms per per cent of distance over a 2M detector at 820 mm against 2–3 px at the distances a crystal is usually collected at. The joint fit then finds a distance/cell pair that fits its own spot positions a little better than the header, commits it, and the pass re-integrated there finds the next pair: a walk along the degenerate direction that the realised residual never ratifies. So the same fit is asked once more with the distance **held at the header**, every other block as free as before — the nested hypothesis "the header distance is right" — and the two are compared on the one residual family that can tell them apart: the **excitation** residual. It never involves the detector, so it is blind to the distance itself; what it sees is the cell scale, and a held fit at a wrong header distance is forced into a wrong cell scale by the spot positions, which the rocking angles then refuse. Where freeing the distance lowers the held-out excitation residual below the held fit's by more than that residual's own standard error, the free fit is committed; where it does not, the held fit is — header distance, refined beam, cell, orientation and axis — and the report says so (`POSTREFINE_DISTANCE_HELD`). The positional residual is deliberately not consulted for this: it is the family whose in-fit gain along the degenerate direction re-integration erases, and pooled with the excitation family it either drowns a decisive excitation gain in its own noise or lends the degenerate direction a gain that is not there. Nothing is tuned here: the only input is the standard error of the residual itself, the same noise the geometry walk's rounds have to beat. The wavelength is never refined on a single crystal for the same reason in its exact form: it scales the spot positions and the rocking angles identically to the cell, so no sweep can tell the two apart at any $2\theta$.
3. **Pass 2** re-indexes de novo and re-integrates at the committed geometry. Only the **detector distance and beam centre** carry over: the refined cell, orientation and axis are what make the distance identifiable, but pass 2 re-indexes from scratch, so they are not propagated. Where the re-index finds a **different** lattice — the two compared on their Niggli-reduced primitive edges, within 2 %, so a symmetric setting is never told apart from its own primitive cell — pass 1's lattice is scored at the refined geometry as a hypothesis of its own, and integrated when it indexes more validation frames; the same lattice found again is kept as the re-index refined it. A re-index that lands on a **larger** cell is judged first on what the two lattices are to each other: one that holds every node of pass 1's is its supercell and is never adopted here (the first pass keeps the smaller of such a pair and reads the class the larger one adds on the integration, §6); any other larger cell — pass 1 can have stood on a wrong lattice that the refined geometry no longer supports — is judged on the pooled validation spots, and stands where it beats chance and puts significantly more of them on itself than pass 1's lattice does at this geometry. The run likewise falls back to pass 1's lattice where the re-index indexes too few frames, and integrates it at the detector move pass 1's post-refinement committed, with the cell **scaled to the distance it will be used at** — since a real-space cell is measured against the distance its spots were seen at, and carrying it across a distance change otherwise scales the whole cell by the ratio of the two — or, where it committed none, at the geometry pass 1's lattice was refined at. The orientation is untouched.

   Pass 2 measures the post-refinement again, and where it still moves the geometry the run **walks**: it re-indexes and re-integrates at what the fit asks for, and repeats. A round is kept only for what it *realises*, not for what the fit predicts, and it can realise a gain in two ways, either of which has to beat its own noise: a lower held-out residual (the standard errors of the two means combined), or a larger share of the validation spots on the lattice beyond chance (the binomial noise of the two shares, z = 3.29). The residual alone misses exactly the errors that cost resolution: it is dominated by the low-resolution reflections, where a distance and the cell scale that compensates it move every spot alike, and its centroids are taken inside a disc centred on the prediction, so they follow the prediction part of the way; the high-resolution validation spots are the first to leave the lattice. A move of a trust-region step or more starts the walk outright. A smaller one is first tried as two indexing probes on the validation frames — at the fit's geometry and at the one in hand, each stopping once the lattice is scored — and pays for a re-integrated round only where the fit's geometry scores higher. The run keeps the best round it reached.

The space group is determined **after** pass 2, on the geometry the run refined, and pass 1 does not search at all: a decision taken on the worse of the two passes and then carried forward is a constraint on the better one, and would have to be reconciled with what pass 2 later found. The guard that chooses which pass is written compares each pass's **first** merge — $P1$ on both sides, full resolution range, before the correction surfaces — which both passes produce anyway, so it never compares statistics computed in two different space groups. Where pass 1 integrated only part of the sweep, pass 2 is judged on a merge of its own integration of the same frames, made the same way, since a merge of more frames holds more reflections and more signal whatever the geometry. What it compares there is the **signal each pass measured**: the count of unique reflections merged at $I/\sigma \ge 2$, less the count at $I/\sigma \le -2$. An empty reflection is as likely to land in either tail, so the second count is the merge's own measure of how much of the first is noise — which is what makes two passes on different lattices comparable: a pass on an $n$-fold supercell merges $n$ times the reflections, most of them empty. Self-consistency cannot do this job — against an external arbiter the signal count named the more accurate geometry (1.0.0-rc.169) on 23 of 27 arm-dataset pairs where $R_\mathrm{meas}$, $CC_{1/2}$ and ISa managed 13, a coin flip — and that merge's own $CC_{1/2}$ least of all, being pooled over the whole range, uncut and uncorrected, so the shells with no signal in them dominate it and they are exactly the shells a geometry move disturbs. The refined pass is sent back only where it merges more unique reflections than its cell can hold, where it measured decisively less signal (10 %, and only where it covers no more of reciprocal space either — a wider integration disk pulls weak reflections in and dilutes the strong fraction without measuring less; between two lattices the reflection count of the smaller is scaled by the integer index of one in the other), or where it lost the axial rows the systematic absences are read off (on a hexagonal lattice all three of its equivalent rows normal to $c$, $h00$, $0k0$ and $h\bar{h}0$: which two of them a pass takes as its axes is its indexing's choice, and two passes that chose differently counted different rows). Where the two passes decided ice differently - one leaves the ice rings out of its merge and the other merges them - the signal and the reflections are counted off the rings, over the reflections both merges hold. One index-time veto is keyed to pass 1's **lattice** rather than its group: a centred pass-1 lattice against a primitive pass-2 one. A pass sent back is pass 1 as it was judged — its whole indexing result is reused, not indexed again de novo at the header geometry, which is a hypothesis nobody had judged.

Only pass 2 is written, as the canonical `<prefix>_*` output. Pass 1's merge exists to give the guard something to judge pass 2 against, so it stops short of the parts of the merge that only fill in a file — the correction surfaces, the twinning and radiation-damage analyses, the R-free flags and the amplitudes — and writes no merged files of its own.

**Goniometer rotation scale.** A stage that turns further than it was commanded to leaves no trace in the file, because the stored $\omega$ values *are* the commanded ones; the excess then presents as the crystal drifting, in this program and in others. The excitation residual already measures it without a new degree of freedom: it rotates by $-\phi\,\mathbf{u}$ with $\mathbf{u}$ an **unnormalised** 3-vector, so $|\mathbf{u}|$ is the factor $k$ by which the stage actually turned, and normalising the axis throws it away. Pass 1 fits $k$ as a single parameter on its rocking events, with the crystal and the axis direction held at their committed values and the angle measured from the centre of the sweep. That fit **under-reads** a real error: it only sees the frames the stored angles still track, and a rate error is exactly what stops them tracking the rest. So it is not acted on directly. Between the passes, at the detector geometry pass 2 runs at, the lattice is indexed under the stored angles and under the fitted $k$, and each is scored on the validation frames spread over the whole sweep, as the share of their spots it puts on the lattice beyond what it puts there at a wrong spindle angle. The fitted $k$ is adopted only where it scores higher by more than the binomial noise of the two scores (z = 3.29); the run then integrates and post-refines at it, fits $k$ again on top of it, and walks to the fixed point of the fit: once off the stored angles, a further step is refused only where the validation frames score it significantly worse, since a first pass indexes through a degree of drift late in the sweep and the frames can score two rates alike while integration at one of them loses half the signal. Where the run integrates pass 1's own lattice at the adopted $k$, that lattice (cell and orientation, the detector and axis held) is first refit at the angles the pass runs at, on the validation frames of the whole sweep, and kept where it indexes no fewer of them - a cell fitted at the stored angles has absorbed part of the rate error and would undo it. Otherwise the stored angles stand. The adopted $k$ drives every later pass (prediction, integration, scaling and the reported oscillation) and is reported as `GONIOMETER_ROTATION_SCALE`, with `GONIOMETER_ROTATION_SCALE_SUSPECT= TRUE`. `--rotation-scale <k>` asserts a calibration and skips all of this.

### 7.6 Detector geometry from powder rings

Everything above fits the geometry to *Bragg* data, where the beam centre is the weakest parameter: it is gauge-coupled to the crystal orientation, which is why §7.5 bounds it to within 15 px of a centre something already believes rather than letting the spots place it freely. A **powder ring has no orientation to be coupled to**. Where it falls on the detector depends on the geometry and on nothing else, which makes a calibrant — LaB₆, silver behenate, CeO₂, silicon — or even ice an independent constraint on exactly the quantity Bragg data cannot pin.

The ring positions are matched to the observed rings and the geometry is refined (Ceres, five parameters: beam centre, distance, and the two detector tilts) so that the $|s|$ predicted at each observed ring point matches the ring it belongs to. The two tilts can be held fixed (`rugnux --no-refine-tilt`, the viewer's *Refine detector tilt* tick box), leaving a three-parameter fit: a tilt a downstream program cannot express is better left out of the fit than refined and then dropped, since the centre and the distance of a tilted fit have already absorbed it.

**Calibrants.** LaB₆, silver behenate, CeO₂ and silicon are held as unit cells and their rings enumerated from them. Ice is held as the hexagonal-ice ring positions of §3.3 instead — measured to 1.522 Å, calculated below it — because hexagonal ice is $P6_3/mmc$ with oxygen on $4f$ and enumerating $hkl$ from its cell would emit rings the oxygen sublattice extinguishes. A calibrant is therefore a list of ring $q$ values throughout, not a cell.

**What a ring can and cannot determine.** A ring is a conic centred on the beam, so a wrong centre makes its apparent radius oscillate once per turn, $r(\phi)=R+\delta_x\cos\phi+\delta_y\sin\phi$, with the **same amplitude on every ring**. A detector tilt $\beta$ produces a $\cos\phi$ term too — not the $\cos2\phi$ one might expect — but one that grows as the ring's radius *squared*, $r(\phi)=R+(R^2/F)(\beta_x\cos\phi+\beta_y\sin\phi)$; the true $\cos2\phi$ term is $O(R^3\beta^2/F^2)$, hundredths of a pixel. The two are therefore separated by how the amplitude scales with radius, which needs **at least two rings** — on a single ring they are exactly degenerate. None of this uses the calibrant's $d$-spacings, so the centre is determined without assuming anything about the standard.

The **distance** is different: it follows from $r=F\tan2\theta$ with $\sin\theta=\lambda/2d$, so a fractional error in the lattice constant passes straight into it, and the $\lambda$–$F$ pair is separated only by the curvature of $\tan(2\arcsin(\lambda/2d))$ across the rings — $\partial\ln r/\partial\ln F=1$ at every ring against $\partial\ln r/\partial\ln\lambda=4\tan\theta/\sin4\theta$, which runs from about 1.05 at low angle to 1.43 at high. That lever collapses as the detector moves back and the rings crowd into small $2\theta$, so distance is a short-distance measurement and the wavelength is better calibrated by other means.

**Reading the rings.** The ring points come from one of two measurements, both accumulated over **every processed image** rather than one. The default reads the **azimuthally-binned profile (§2) summed over the run**: for each ring and each azimuthal sector, the radial peak is fitted against a locally interpolated background and the measured $(q,\phi)$ mapped back through the current geometry to the pixel it came from. The alternative pools the **spot lists**, which samples each arc wherever the spot finder's threshold happens to bite. The accumulated profile is the same size however many images went into it; the pooled spot list is capped, each image contributing an equal share.

A plain radial profile — one azimuthal sector — has averaged the ring over every direction and carries no centre at all, so the profile route requires at least four sectors and uses 32 by default. Sixteen to thirty-two are enough; beyond that the limit is the ring's own texture, not counting statistics.

The extraction window around a ring is capped at half the gap to its neighbour, because the background under a peak is taken from the ends of that window: hexagonal ice has a triplet of rings (1.947, 1.916 and 1.882 Å) whose neighbours sit only 0.05–0.06 Å⁻¹ apart in $q = 2\pi/d$, which a fixed window merges into a single peak. Where only one ring is in reach the two tilts are held at their input values rather than fitted, since on a single ring they are degenerate with the centre (above) and the fit would otherwise trade the centre away for them.

### 7.7 Stills: a given cell and the detector modules

**A given cell is a prior.** On stills a cell and a distance are degenerate near the
beam - a spot's radius fixes only their ratio - and are told apart only by the curvature of
$r=D\tan2\theta$ against $\sin\theta$ at high angle. The stills geometry refinement therefore refines
the beam centre, the distance and the cell together over the strong frames: the cell lengths and the
angles its crystal system leaves free (the monoclinic $\beta$, all three triclinic angles), each held to
the given cell by a Gaussian prior of 1 % on a length and 1° on an angle, weighed against the spots'
scatter of about a pixel. On a bundle of strong frames the spots outweigh the prior wherever they
determine the cell, so it decides only what they leave open. Holding the angles instead puts a wrong
angle into the lengths and the distance. The log states how far the refined cell is from the one it started
from (scale, each length, each angle) and how far the distance moved. A distance given with
`--detector-distance` is held, and the cell alone takes up its error. Frames are matched to the given
cell in any setting of the same lattice, and are described on its axes.

With `-C` the run always uses the cell given; the frames' own evidence is reported, never acted on. Two
warnings say where it disagrees with them, each with both numbers. Where the geometry refinement moves the cell's
shape (a length beyond the common scale, which trades with the distance) more than 3 % or an angle more than 3°
from what was given. And where, at the centre and distance the stills geometry trial decides (§1.4), the cell
the trial's 96-frame sample indexes to de novo puts more than 1/0.9 times as many of its spots on the lattice as
the cell given: the cell given may then be another crystal form than most of the frames, or a shape they do not
have - the same lattice in a shape it does not have still indexes the frames, at a distance of its own, and
merges far worse than the run without `-C`.

**One crystal form.** A sample can hold two crystal forms, and a known-cell indexer fits both to the
given cell's orientation search; their refined cells then fall into two volume populations, and
merging both mixes two structures. The populations are the peaks of the histogram of
$v/v_\mathrm{given}-1$, each out to the valley on either side that separates it from another, with a bin
that follows the spread of the data, so neither a population's width nor its distance to the next is a
fixed number. The frames merged are the population whose mean cell is nearest the given cell, judged
first by its proportions - the ratios of its edges and the cosines of its angles, each frame's cell put
in the given cell's order of axes - and by its size at a third of that weight. The volume alone does not
say which population is the given cell's: it scales with the detector distance the frames were refined
at, while the proportions do not change with the distance. A run with
one population has no such valley and keeps every frame. The log says how many frames were left out on either side. The stills
geometry refinement fits on the same population: its sampled frames are filtered by it before the bundle
and the module placement are formed, the population told from the strong frames (at least 20 indexed
spots), whose cells show the valley between two forms where a weak frame's cell spreads across it.

Without a given cell the same question is asked of the frames on the run's own cell (within the
indexing tolerance of it), whose two forms can lie inside that tolerance. Each frame's cell is put on
the run's axes (of the orders of its axes, the one nearest the run's cell, so two near-equal axes indexed
the other way round compare alike), described by its edges as logarithms, and projected on the direction
the cells spread along most, which is the direction between two forms where there are two. The angles are
left out: a still's refined angles carry the indexing more than the crystal - one form comes out with its
monoclinic angle on one axis or another, or held at 90° - and spread more than two forms' angles differ.
The populations of that coordinate are found as above; the largest is merged, and the next, where it
holds at least a tenth of the frames and its mean shape is at least 1 % from the major one's (closer
groups are one form whose cell drifts), is left out of the merge and reported (`CELL_FORMS`, see the
report), with its cell to process it with `-C`. The cell written is the merged frames' own, with or
without a given cell.

**Detector modules.** Where the detector is described module by module
([Module geometry](RUGNUX_FORMATS.md#module-geometry)), the same refinement places each module with
enough spots on its frames' lattices as a rigid block - a shift and an in-plane turn - where that
predicts held-out spots better: the strong frames are split in half, each half fitted with the modules
fixed and with them placed, and scored on the other. The placement is used if it predicts the held-out
spots better as a whole, and then each module keeps its move only if the held-out spots on that module
are predicted better; the others go back to where they were given and the placement is fitted again.
On a detector of many modules the outer ones, reached only by a few strong high-resolution spots, are
the ones this decides on. `--panel-refine` keeps every move without the tests, `--panel-refine=off` none. The placement starts from the beam, the distance and the cell fitted on the same frames with the modules held,
each frame's lattice taken from that fit, not from the file's geometry, so an error of the starting distance or centre is not taken up by the modules.
The modules move only relative to one another: a
gauge holds their spot-weighted mean shift, turn and outward push, and with the detector tilt refined
also the two tilt-like gradients across the detector, at zero, so the beam centre, distance, tilt and
crystal orientations carry what all modules share. A coarse search of each module's position comes
first, scored like the beam centre by the spots that land on a lattice. The placement is used from
there on for a foreign multi-panel detector and for modules given as a CrystFEL `.geom`; for a JUNGFRAU
master it is measured and reported only.
