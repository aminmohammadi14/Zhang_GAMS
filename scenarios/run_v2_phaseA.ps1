$root = "C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS"
$gams = "C:\GAMS\54\gams.exe"

$jobs = @(
    # PHASE 3: 1 day, 1 year, deterministic, full DistFlow + SOCP + binary ESS
    @{ gms="main.gms"; tag="v2_p3_d1y1"; args=@("--STRATEGY=1","--USE_UNC=0","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=1","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--RESDIR=results_v2") },
    # PARITY CHECK: Zhang_Complete_V2.gms identical run to v2_p3_d1y1
    @{ gms="Zhang_Complete_V2.gms"; tag="v2_complete_p3"; args=@("--STRATEGY=1","--USE_UNC=0","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=1","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--RESDIR=results_v2") },
    # PHASE 4: 4 days, 1 year, deterministic, full DistFlow + SOCP + binary ESS
    @{ gms="main.gms"; tag="v2_p4_1yr"; args=@("--STRATEGY=1","--USE_UNC=0","--T_LIMIT=1","--S_LIMIT=4","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=1","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--RESDIR=results_v2") },
    # PHASE 9: Complete ADM-CCP (1 yr, 1 day, full DistFlow + SOCP + binary ESS, strict gating)
    @{ gms="main.gms"; tag="v2_p9_admccp_1d"; args=@("--STRATEGY=1","--USE_UNC=1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=1","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--ALG_MODE=ADM_CCP","--K_MAX=2","--S_MAX_IN=3","--RESDIR=results_v2") },
    # PHASE 10d: Controlled TN-PDN mapping comparison (1 yr, 1 day, LinDF HiGHS)
    @{ gms="main.gms"; tag="v2_map_a"; args=@("--STRATEGY=1","--USE_UNC=1","--MAP_OPT=3","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=0","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2","--RESDIR=results_v2") },
    @{ gms="main.gms"; tag="v2_map_b"; args=@("--STRATEGY=1","--USE_UNC=1","--MAP_OPT=1","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=0","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2","--RESDIR=results_v2") },
    @{ gms="main.gms"; tag="v2_map_c"; args=@("--STRATEGY=1","--USE_UNC=1","--MAP_OPT=2","--T_LIMIT=1","--S_LIMIT=1","--TWO_STAGE=1","--USE_DISTFLOW=1","--USE_SOCP=0","--USE_ESS_BIN=1","--CARBON_AGG_MODE=1","--ALG_MODE=ADM_ONLY","--K_MAX=1","--S_MAX_IN=2","--RESDIR=results_v2") }
)

foreach ($j in $jobs) {
    $tag = $j.tag
    $gms = $j.gms
    Write-Host "================ RUNNING $tag ($gms) ================"
    $allArgs = @("$root\$gms", "curdir=$root", "--RUN_TAG=$tag", "o=$root\results_v2\$tag.lst", "lo=2", "solprint=0", "limrow=0", "limcol=0") + $j.args
    & $gams @allArgs
    $rc = $LASTEXITCODE
    Write-Host "EXIT CODE for $tag = $rc"
    if (Test-Path "$root\results_v2\res_$tag.gdx") {
        & "C:\GAMS\54\gdxdump.exe" "$root\results_v2\res_$tag.gdx" symb=rep_summary format=csv
    }
}
Write-Host "=== V2 PHASE A COMPLETE ==="
