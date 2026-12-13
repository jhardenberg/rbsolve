# Guidance for coding agents

rbsolve is a Fortran 77 pseudospectral solver for Rayleigh-Bénard and related convection problems. Read `README.md` and `docs/` before changing the code.

## Every pull request

- Add an entry to `CHANGELOG.md` under **Unreleased**, in the same pull request. One or two lines: a bold short title, what changed for the user, and a link to the pull request. Newest entries go first.
- Say in the entry if the change alters how the code is built or run (options in `config.h`, `param.h` or `param_namelist`, file formats, Makefile targets) or changes results.
- Update `README.md` and `docs/` when usage changes.
- Run `tests/run_ci.sh` and report what was tested and what was not.

## Releases

Tags are made by the maintainer. When a release is prepared, move the Unreleased entries under a new version heading with its date and update the comparison links.
