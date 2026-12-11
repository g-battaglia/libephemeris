# Coverage, precision and limitations

## Choose data for the question

Coverage belongs to each file, body and model, not just a precision-tier name.
An event search needs a surrounding interval; a file containing the starting
epoch may still be too short. Inspect the selected assets with
`libephemeris status -vv` and `libephemeris leb info FILE --json`.

- Missing/corrupt explicit LEB data are errors in forced LEB mode. Provision
  the required group or deliberately choose another supported provider.
- The optional Keplerian minor-body fallback does not implement surface
  parallax or barycentric origin transformations even when the corresponding
  flags are returned. Use tracing to identify the selected numerical provider;
  the ASSIST apparent/origin corrections do not extend to this legacy fallback.
- The Rust opaque held-state HELCTR projection uses the local heliocentric
  light-time model without a main Sun trajectory. Unlike the owned trajectory,
  it does not translate the Sun during light travel. Held and owned positions
  are therefore not interchangeable at that precision.
- Owned ASSIST apparent rates differentiate the finite-emission geometric
  ray and its local apparent projection. The convergence tests are model-relative;
  they do not bound the physical uncertainty of close encounters or establish
  universal station-time accuracy. Independent scalar orbit reintegrations can
  exhibit roundoff at the scale of very fine angular rate comparisons. At a
  correction-policy boundary the derivative follows the central smooth branch,
  not the jump between branches. If the bounded same-branch rate refinement
  cannot establish convergence, a SPEED request fails rather than publishing
  an unqualified derivative. This can require more projection evaluations than
  the old fixed stencil; a position-only request does not run that refinement.
  An angular coordinate at its pole has no unique longitude rate. Near a
  kernel endpoint, the centre may be available but not the neighbouring times
  needed by the light-time and rate models. A valid one-sided derivative
  requires convergence on the available branch. See the
  [qualification procedures](../tools/bench/combined-scientific-results.md).
- The ASSIST model-relative derivative checks retain the existing apparent
  place conventions: bias-free long-term frame rotations, propagation time
  expressed as the implemented ephemeris-day clock, and first-order annual
  aberration. They do not establish equality to a fully relativistic,
  frame-bias-aware ICRS/TDB apparent-place solution. Clock and frame choices
  can be significant for very close, rapidly moving targets.
- The immutable data-v4 angular node retains its 0.05-day ordinary stencil.
  Its rates can differ from the refined native JPL node, including the sign
  near a reversal. Explicit native SPEED3 retains its legacy sampling and is
  not a higher-accuracy promise than ordinary SPEED. Select an authenticated
  [C1 node group](local-leb-groups.md) for a coherent stored position/derivative.
  TRUE_NODE's improved frame tangent includes the moving equator; other
  legacy lunar points and the separate `nod_aps` reducer retain their existing
  frame/rate conventions, so their reported node rates need not be identical.
- For minor bodies, enable `set_strict_precision(True)` when an approximate
  fallback must be refused on native JPL and explicit local-group routes.
  Legacy forced `leb` data-v4 retains its historical curated Keplerian fallback
  even in strict mode; inspect the serving trace in that configuration.
  An osculating Kepler orbit is not a long-term perturbed trajectory. Forced
  LEB heliocentric searches for the stored asteroid channels require actual
  stored apparent support at every accepted sample; a Keplerian fallback is
  not a valid crossing of the stored trajectory.
- Some hypothetical-body names have no source-complete model. Unsupported
  calculations fail rather than inventing an orbit.
- Placidus and some other house definitions can fail at polar latitudes.
  Choose another system explicitly, or use the documented fallback helper
  and inspect which system was served.
- Eclipse and visibility searches have bounded numerical domains. Missing or
  unbracketed contact slots may be zero; do not turn every zero into a claim
  that an event is physically absent.

## Interpreting precision

More decimal places do not mean greater physical accuracy. Keep these separate:

1. **Source uncertainty:** observational and dynamical-model uncertainty.
2. **Interpolation/numerics:** how accurately stored or computed models are evaluated.
3. **Conventions:** clocks, reference frame, origin, apparent corrections,
   sidereal definition and observer location.

Align these before comparing programs. For historical events, uncertainty in
Earth's rotation (Delta-T) can dominate a very precise orbital interpolation.
LEB component error budgets are not blanket apparent-angle or event-time bounds.
See the [manual's precision chapter](../beginners-manual/en/14-precision-performance.md)
and [scientific sources](sources.md).

The v3.2.1 migration criteria were 0.001 arcsecond for angles, relative 1e-8
for distances, relative 1e-6 for rates (absolute 1e-6 degree/day near zero),
1 microsecond for clocks, 1 second for event times, 1e-6 for event geometry,
1e-5 degree for geographic coordinates and 0.001 magnitude for photometry.
These are comparison criteria under aligned, authenticated inputs, **not a
claim that every configuration meets them or an absolute-accuracy certificate**.
Flags, indices and public result layouts have separate compatibility checks.

Canonical GMST separates UT1 Earth rotation from a continuous TT celestial
origin using the VCW pole model and an IAU 2006 datum. Its numerical domain is
±2000 Julian centuries from J2000; the recorded 29,265-pair comparison reached
0.002420222 microarcseconds against a high-precision construction. That is a
finite numerical comparison, not observational accuracy of ancient precession.
See [the implementation](../core/src/time/canonical_sidereal.rs) for the model.

## Models with additional scope

**Stars:** the compiled 1,447-entry catalog combines astrometry and static
photometry. Proper-motion uncertainty grows away from the catalog epoch;
catalog magnitude does not predict a variable star's current brightness.
Spica's Johnson V magnitude is 0.98 (Hipparcos H5), correcting v3's 1.04.

**Atmosphere:** refraction and naked-eye visibility depend on pressure,
temperature, extinction, twilight and the observer. Positive geometric altitude
alone does not establish visibility. A model cannot account for local clouds
or terrain unless those inputs are explicitly represented.

**N-body:** integration is native Rust, not REBOUND/ASSIST. Named solar maps
can expose stationary-Sun/massless-target reductions rather than general
many-particle encounter algorithms. A prescribed JPL trajectory and the chosen
force model need not match: JPL's N16 contains trajectories from the larger
mutually perturbed N373 solution. Integrating only the other fifteen N16 bodies
is not the same physics. Selected-file constants, perturbers and pole policy
must be stated when interpreting a propagation result.

## Runtime and distribution

Global setters are process-wide; use contexts for observer/sidereal state and
configure shared resources before workers start. Native calls release the GIL
but remain synchronous. Cancelling an awaiting request does not stop a solver.
Indexed coefficient limits do not cap total process memory.

Use a wheel built for your OS/architecture. ABI3 targets supported GIL-enabled
CPython versions, not arbitrary free-threaded interpreters. Source installs
need the native toolchain. See [installation](installation.md) and
[migration](../MIGRATION.md) for supported interfaces and changed behavior.
