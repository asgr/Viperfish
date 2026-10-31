# AGENTS.md — Viperfish

R package (LGPL-3) that builds SEDs from Shark / Stingray semi-analytic model outputs using ProSpect.

## Layout
- `R/genShark.R`, `R/genSting.R`: SED generation drivers for Shark / Stingray.
- `R/genSED.R`, `R/getSFH.R`: SED and star-formation-history helpers.
- `R/write.dataset.R`: HDF5 output writing.
- `R/utils.R`: small helpers (`get_shark_path`).
- `R/constants.R`: unit-conversion constants (dot-prefixed, so NOT exported).
- `NAMESPACE` is hand-written (`exportPattern("^[[:alpha:]]+")`); do not regenerate with roxygen without checking.
- `man/` is hand-maintained Rd files; update when changing exported signatures.

## Dependencies
Depends: ProSpect, data.table, hdf5r. ProSpect and celestial are on GitHub (`asgr/ProSpect`, `asgr/celestial`); hdf5r needs system libhdf5.

## Testing
- Tests use testthat (3rd edition not required) in `tests/testthat/`, run by `tests/testthat.R`.
- Run: `Rscript -e 'devtools::test()'` or `R CMD check .`
- Access non-exported objects (e.g. `.mpc_to_m`) via `asNamespace("Viperfish")`.
- Heavy functions need Shark/Stingray HDF5 data and are not unit tested; prefer testing small pure helpers, and use temp files (`tempfile()`) for fixtures. Add new tests when adding helpers.

## CI
`.github/workflows/R-CMD-check.yaml` runs R CMD check (including tests) on Linux (release, devel) and macOS.

## Conventions
- Bump `Version`/`Date` in `DESCRIPTION` for user-visible changes.
- Match existing style (`=` assignment, `checkmate` assertions for input validation).
- Never commit data files or secrets.
