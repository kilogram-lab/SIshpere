$ErrorActionPreference = "Stop"

if (-not $env:SISHERE_RAW_DIR) {
    throw "Set SISHERE_RAW_DIR to the input folder containing raw_exp_mat.h5, log_exp_mat_data.h5, and metadata.feather."
}

$projectDir = $PSScriptRoot
Push-Location $projectDir
try {
    python .\00_export_metadata.py
    if ($LASTEXITCODE -ne 0) { throw "Metadata export failed (exit $LASTEXITCODE)." }

    Rscript --vanilla .\01_run_analysis.R
    if ($LASTEXITCODE -ne 0) { throw "Seurat workflow failed (exit $LASTEXITCODE)." }

    Rscript --vanilla .\02_tam_comparison.R
    if ($LASTEXITCODE -ne 0) { throw "TAM comparison workflow failed (exit $LASTEXITCODE)." }

    Rscript --vanilla .\03_cell_composition_pie.R
    if ($LASTEXITCODE -ne 0) { throw "Whole-tissue cell composition chart failed (exit $LASTEXITCODE)." }

    Rscript --vanilla .\04_user_defined_TAM_pie.R
    if ($LASTEXITCODE -ne 0) { throw "User-defined TAM chart failed (exit $LASTEXITCODE)." }
}
finally {
    Pop-Location
}
