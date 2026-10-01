# TB QSP

QSP model comparing HPMZ vs standard HRZE for drug-sensitive TB. See `CLAUDE.md` for status and `docs/validation_gates.md` for gate results.

    bash scripts/cloud_setup.sh                      # Linux/cloud
    julia --project=. scripts/02_calibrate_bacterial_dynamics.jl
