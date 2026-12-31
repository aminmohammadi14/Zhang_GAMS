$root = "C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS"
$gams = "C:\GAMS\54\gams.exe"

$jobs = @(
    @{ tag="strat2_1d";    args=@("--STRATEGY=2","--USE_UNC=1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0") },
    @{ tag="strat6_47s";   args=@("--STRATEGY=6","--USE_UNC=1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="strat7_47s";   args=@("--STRATEGY=7","--USE_UNC=1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="sens_kdev_20"; args=@("--STRATEGY=1","--USE_UNC=1","--KAPPA_DEV=2.0","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="sens_flex_02"; args=@("--STRATEGY=1","--USE_UNC=1","--FLEX_NEG=-0.2","--FLEX_POS=0.1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="sens_flex_10"; args=@("--STRATEGY=1","--USE_UNC=1","--FLEX_NEG=-1.0","--FLEX_POS=0.5","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") },
    @{ tag="sens_dist01";  args=@("--STRATEGY=1","--USE_UNC=1","--DIST_SCALE=0.1","--ALPHA_TR=0.05","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_SOCP=0","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2") }
)

foreach ($j in $jobs) {
    $tag = $j.tag
    Write-Host "================ RUNNING $tag ================"
    $allArgs = @("$root\main.gms", "curdir=$root", "--RUN_TAG=$tag", "o=$root\results\$tag.lst", "lo=2", "solprint=0", "limrow=0", "limcol=0") + $j.args
    & $gams @allArgs
    $rc = $LASTEXITCODE
    Write-Host "EXIT CODE for $tag = $rc"
    if (Test-Path "$root\results\res_$tag.gdx") {
        & "C:\GAMS\54\gdxdump.exe" "$root\results\res_$tag.gdx" symb=rep_summary format=csv
    }
}
Write-Host "=== SECONDARY SUITE COMPLETE ==="
