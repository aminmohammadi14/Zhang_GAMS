$root = "C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS"
$gams = "C:\GAMS\54\gams.exe"

# Rebuild Zhang_Complete_V2.gms cleanly
& "C:\GAMS\54\GMSPython\python.exe" "$root\tools\build_complete_v2.py"

$jobs = @(
    # 1. Full 5-year (480h) V2 Strategy I: BUS_DUAL + mode 1 carbon + corrected Eq 48 + exact locked u_ess (LinDF)
    @{ tag="v2_strat1_5yr_lindf"; args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--ESS_LOCK_HEUR=1","--USE_DISTFLOW=1","--USE_SOCP=0","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--PV_UNC_MODE=1","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=3","--RESDIR=results_v2") },
    # 2. Full 5-year (480h) V2 Strategy I: PAPER_CLOSED_FORM (PV_UNC_MODE=2)
    @{ tag="v2_strat1_5yr_pvc2";  args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--ESS_LOCK_HEUR=1","--USE_DISTFLOW=1","--USE_SOCP=0","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--PV_UNC_MODE=2","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=3","--RESDIR=results_v2") },
    # 3. Full 5-year (480h) V2 Strategy I: EXACT DistFlow SOCP (IPOPT + exact locked u_ess)
    @{ tag="v2_strat1_5yr_socp";  args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--ESS_LOCK_HEUR=1","--USE_DISTFLOW=1","--USE_SOCP=1","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--PV_UNC_MODE=1","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2","--RESDIR=results_v2") }
)

foreach ($j in $jobs) {
    $tag = $j.tag
    Write-Host "================ RUNNING $tag ================"
    $allArgs = @("$root\main.gms", "curdir=$root", "--RUN_TAG=$tag", "o=$root\results_v2\$tag.lst", "lo=2", "solprint=0", "limrow=0", "limcol=0") + $j.args
    & $gams @allArgs
    $rc = $LASTEXITCODE
    Write-Host "EXIT CODE for $tag = $rc"
    if (Test-Path "$root\results_v2\res_$tag.gdx") {
        & "C:\GAMS\54\gdxdump.exe" "$root\results_v2\res_$tag.gdx" symb=rep_summary format=csv
    }
}
Write-Host "=== V2 PHASE C COMPLETE ==="
