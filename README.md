# rigcad-brep

RigCAD / C2's exact boundary-representation (B-rep) solid modeling kernel in safe Rust.

`rigcad-brep` is a C2-owned derivative kernel forked from `solidcore` (which ported NVIDIA's Apache-2.0 SMLib from `NVIDIA-Omniverse/usd-brep` v1.0.1), stripped of unrelated application tooling/fixtures and unified directly with C2's shared geometry foundation (`geo-core`, `robust-predicates`, `cdt`).

See [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), and [`ATTRIBUTION.md`](ATTRIBUTION.md) for Apache-2.0 attribution and upstream provenance.

## Crates

- `rigcad-brep` — public kernel facade re-exporting kernel, sweep, blend, and offset layers
- `rigcad-brep-kernel` — core analytic/NURBS geometry, topology, SSI, booleans, mass properties, and queries
- `rigcad-brep-sweep` — sweeps, lofts, skins, and planar prisms
- `rigcad-brep-blend` — rolling-ball fillets, chamfers, miters, and setbacks
- `rigcad-brep-offset` — face offsetting, shelling, thickening, and draft
- `rigcad-brep-ops` — high-level B-rep modeling operations and session/cancellation wrappers
- `rigcad-brep-record` — portable B-rep, profile, and STEP Part 21 data records
- `rigcad-brep-convert` — lossless conversions between kernel and record representations
- `rigcad-brep-tess` — face/edge tessellation planner and display mesh evaluator
- `rigcad-brep-step` — STEP AP214/AP242 topology reader and writer
- `rigcad-brep-failure` — structured failure kinds and response codes
- `rigcad-brep-values` — primitive CAD scalar/value data types
