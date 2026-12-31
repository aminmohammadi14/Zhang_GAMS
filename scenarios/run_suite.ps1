$root = "C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS"
$gams = "C:\GAMS\54\gams.exe"

# Rebuild standalone Zhang_Complete.gms
& "C:\GAMS\54\GMSPython\python.exe" "$root\tools\build_complete_gms.py"

$jobs = @(
    # TEST 14: Zero-uncertainty robust model consistency vs deterministic (1 yr, 1 day)
    @{ tag="test14_zerounc"; args=@("--STRATEGY=1","--USE_UNC=1","--KAPPA_DEV=0","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="test14_detref";  args=@("--STRATEGY=1","--USE_UNC=0","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0") },
    # TEST 17: Full Algorithm 1 ADM-CCP (inner Eq 62 + outer Eq 65 QC, 1 yr, 4 days, exact SOCP)
    @{ tag="test17_admccp";  args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=1","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=1","--ALG_MODE=ADM_CCP","--K_MAX=1","--S_MAX_IN=3") },
    # TEST 18 & 19: Full 5-year Strategies I-V (480 hours each, apples-to-apples HiGHS comparison!)
    @{ tag="strat1"; args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=3") },
    @{ tag="strat2"; args=@("--STRATEGY=2","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=0") },
    @{ tag="strat3"; args=@("--STRATEGY=3","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=3") },
    @{ tag="strat4"; args=@("--STRATEGY=4","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=0") },
    @{ tag="strat5"; args=@("--STRATEGY=5","--USE_UNC=1","--T_LIMIT=5","--S_LIMIT=4","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=3") }
)

foreach ($j in $jobs) {
    $tag = $j.tag
    Write-Host "================ RUNNING $tag ================"
    $allArgs = @("$root\main.gms", "curdir=$root", "--RUN_TAG=$tag", "o=$root\results\$tag.lst", "lo=2") + $j.args
    & $gams @allArgs
    $rc = $LASTEXITCODE
    Write-Host "EXIT CODE for $tag = $rc"
    if (Test-Path "$root\results\res_$tag.gdx") {
        & "C:\GAMS\54\gdxdump.exe" "$root\results\res_$tag.gdx" symb=rep_summary format=csv
    }
}
Write-Host "=== ALL SUITE RUNS COMPLETE ==="
