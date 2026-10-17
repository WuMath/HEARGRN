param(
    [string]$Python = "python",
    [string]$CellOraclePython = "python",
    [string[]]$CellLines = @('A549','HepG2','IMR90','K562','MCF7','GM12878'),
    [int]$Tfs = 8,
    [int]$Targets = 40,
    [double]$ContactQuantile = 0.75,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'
$codeRoot = Split-Path -Parent $PSScriptRoot
$python = (Get-Command $Python -ErrorAction Stop).Source
$benchmark = Join-Path $codeRoot 'src\benchmark_scenicplus_cell_lines.py'
$output = Join-Path $codeRoot 'result\scenicplus_six_cell_lines'
if (-not (Test-Path -LiteralPath $python)) { throw "Missing baseline Python: $python" }
$rscript = (Get-Command Rscript -ErrorAction Stop).Source
$drive = $codeRoot.Substring(0,1).ToLowerInvariant()
$wslCode = '/mnt/' + $drive + $codeRoot.Substring(2).Replace('\','/')
$wslOutput = "$wslCode/result/scenicplus_six_cell_lines"
# CellOraclePython is resolved within WSL Ubuntu. Set it to that environment interpreter.

function Invoke-Checked([string]$Program, [string[]]$Arguments) {
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "Command failed (exit $LASTEXITCODE): $Program $($Arguments -join ' ')"
    }
}

Push-Location $codeRoot
try {
    foreach ($cell in $CellLines) {
        Write-Host "=== $cell ==="
        $common = @('--cell-line', $cell)
        $panel = @('--tfs', "$Tfs", '--targets', "$Targets")
        $reference = @('--contact-quantile', "$ContactQuantile")
        $forceArg = if ($Force) { @('--force') } else { @() }
        Invoke-Checked $python (@($benchmark, 'prepare') + $common + $panel + $forceArg)
        Invoke-Checked $python (@($benchmark, 'reference') + $common + $reference + $forceArg)
        Invoke-Checked $python (@($benchmark, 'fit-rna') + $common + $forceArg)
        $cellOut = Join-Path $output $cell
        $pando = Join-Path $cellOut 'pando_input'
        $figr = Join-Path $cellOut 'figr_input'
        if ($Force -or -not (Test-Path -LiteralPath (Join-Path $pando 'pando_coefficients.csv'))) {
            Invoke-Checked $rscript @('src\run_pando_bmmc.R', $pando)
        }
        if ($Force -or -not (Test-Path -LiteralPath (Join-Path $figr 'figr_grn.csv'))) {
            Invoke-Checked $rscript @('src\run_figr_bmmc.R', $figr)
        }
        Invoke-Checked $python (@($benchmark, 'rescue') + $common)
        $oracleOutput = Join-Path $cellOut 'celloracle_grn.csv'
        if ($Force -or -not (Test-Path -LiteralPath $oracleOutput)) {
            if ($Force -and (Test-Path -LiteralPath $oracleOutput)) {
                Remove-Item -LiteralPath $oracleOutput
            }
            Invoke-Checked 'wsl' @('-d','Ubuntu','--',$cellOraclePython,
                "$wslCode/src/run_celloracle_bmmc.py",'--root',$wslOutput,
                '--groups',$cell)
        }
        Invoke-Checked $python (@($benchmark, 'score') + $common)
    }
    $expected = @('GM12878','A549','HepG2','IMR90','K562','MCF7')
    $missing = @($expected | Where-Object {
        -not (Test-Path -LiteralPath (Join-Path (Join-Path $output $_) 'metrics.csv'))
    })
    if ($missing.Count -eq 0) {
        Invoke-Checked $python @($benchmark, 'summarize')
        Write-Host "Complete: $(Join-Path $output 'all_metrics.csv')"
    } else {
        Write-Host "Finished requested cell lines. Combined table awaits: $($missing -join ', ')"
    }
}
finally {
    Pop-Location
}
