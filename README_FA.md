# پروژه بازتولید علمی Zhang_GAMS (نسخه V2_SCIENTIFIC_CORRECTION)

بازتولید مستقل، سختگیرانه و قابل بازآزمایی مقاله زیر در **GAMS 54.4.0**:

> K. Zhang, Y. Xu, Y. Zheng, D. Yang, W. Wu, and H. Sun,  
> **"Robust Renewable Charging Station Planning with Spatio-temporal Flexibility and Continuous Endogenous Uncertainty,"**  
> *IEEE Transactions on Transportation Electrification*, 2026, DOI: `10.1109/TTE.2026.3699325`.

## ساختار مخزن
- `backups/V1_ORIGINAL_AUDITED/` — نسخه پشتیبان کامل و دست‌نخورده V1 همراه با مانیفست SHA-256 (`documentation_v2/V1_SHA256_MANIFEST.csv`).
- `data/raw/` — ۱۴ فایل اصلی نویسندگان (کاملاً بدون تغییر).
- `data/processed/` — فقط ورودی‌های بهینه‌ساز (`input_data.gdx`).
- `data/benchmark/` — فقط نتایج منتشرشده مقاله برای اعتبارسنجی (`benchmark.gdx`).
- `model/` — ماژول‌های اصلاح‌شده GAMS (`sets_and_params`, `ddcdt_module`, `tn_operation`, `pdn_distflow`, `robust_reformulation`, `objectives`, `strategy_variants`).
- `algorithms/adm_ccp.gms` — الگوریتم ترکیبی ADM-CCP با کنترل سختگیرانه وضعیت حل‌گر و ثبت تمامی باقیمانده‌ها.
- `main.gms` — نقطه ورود ماژولار V2.
- `Zhang_Complete_V2.gms` — نسخه تک‌فایل مستقل و کامل V2 (تولیدشده از همان منبع مشترک ماژولار).
- `results_v2/` — نتایج مجزای V2 (بدون بازنویسی `results/` نسخه V1).
- `validation_v2/` — گزارش‌های ممیزی، بازحساب ۴ حالت A/B/C/D، بررسی ۱۲۰ ترکیب معادله ۴۹ و بررسی پخش بار مستقل BFS.
- `excel_v2/` — هر ۱۵ فایل اکسل اعتبارسنجی و گزارش‌گیری (`01_Input_Data_Audit.xlsx` تا `15_Missing_Parameters.xlsx`).
- `documentation_v2/` — `AUTHOR_QUESTIONS_V2.md` (۱۷ سؤال دقیق فنی برای نویسندگان) و `V1_SHA256_MANIFEST.csv`.

## اصلاحات علمی کلیدی نسبت به V1
1. **معادله ۴۸ (هزینه انحراف مسیر حمل‌ونقل):** اصلاح به فرم صحیح به‌ازای هر مبدأ (`detour_origin(n,h,t)` و سپس جمع روی `n`). تست دو مبدأ مستقل × ۲۰۰۰ km·kW دقیقاً `4 USD` می‌دهد (به‌جای `6 USD` غلط در V1).
2. **معادلات ۷ و ۵۳ (تجمیع هزینه کربن):** تغییر پیش‌فرض به `CARBON_AGG_MODE=1` یعنی `D_s * max_k(c_k*CE + b_k)`. تست ۲۰۰ tCO2/روز × ۹۰ روز دقیقاً `225 kUSD` می‌دهد (به‌جای `713.5 kUSD`).
3. **معادله ۳۶ (مکمل بودن ESS):** افزودن متغیر دودویی `u_ess(n,h,t,s)` با کران ثابت معتبر (بدون ضرب دودویی در ظرفیت) و حذف ۲۴ نقض شارژ/دشارژ هم‌زمان نسخه V1.
4. **شبکه توزیع و DistFlow:** افزودن `P_loss`, `Q_loss`، خروجی کامل `P_br, Q_br, P_loss, Q_loss, I_sq, V_sq` در GDX، گزارش واقعی `V_min/V_max` و تفکیک `SOCP violation` از `SOCP slack`.
5. **عدم‌قطعیت PV:** پشتیبانی جداگانه از `PV_UNC_MODE=1 (BUS_DUAL)` و `PV_UNC_MODE=2 (PAPER_CLOSED_FORM)`.
6. **الگوریتم ۱ ADM-CCP:** رد خودکار جواب‌های ناموجه (`mstat=6` / خطای دوگان)، ثبت `d_nu, d_theta, d_lam, bilin_res_max, norm_diff` و کد توقف واقعی.
7. **استراتژی II و VI/VII:** جداسازی آستانه `0.5 MW` از ضریب `B_tr = 500*alpha_tr` در معادله ۶۷، افزودن متغیر دوگان نرمال‌سازی احتمال `lam_0` در معادله ۷۰ و جلوگیری از نگاشت ساختگی ۴۷ سایته در حالت `STRICT`.

## اجرای سریع
```powershell
# فاز ۳: یک روز، یک سال، قطعی، DistFlow + SOCP + ESS دودویی
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=1 --USE_UNC=0 --T_LIMIT=1 --S_LIMIT=1 --TWO_STAGE=1 --USE_DISTFLOW=1 --USE_SOCP=1 --USE_ESS_BIN=1 --CARBON_AGG_MODE=1 --RESDIR=results_v2 --RUN_TAG=v2_p3_d1y1

# اجرای نسخه تک‌فایل مستقل
C:\GAMS\54\gams.exe Zhang_Complete_V2.gms curdir=. --STRATEGY=1 --USE_UNC=0 --T_LIMIT=1 --S_LIMIT=1 --TWO_STAGE=1 --USE_DISTFLOW=1 --USE_SOCP=1 --USE_ESS_BIN=1 --CARBON_AGG_MODE=1 --RESDIR=results_v2 --RUN_TAG=v2_complete_p3

# اجرای کامل ۵ ساله Strategy I
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=1 --USE_UNC=1 --T_LIMIT=5 --S_LIMIT=4 --TWO_STAGE=1 --ESS_LOCK_HEUR=1 --USE_DISTFLOW=1 --USE_SOCP=1 --USE_ESS_BIN=1 --CARBON_AGG_MODE=1 --PV_UNC_MODE=1 --RESDIR=results_v2 --RUN_TAG=v2_strat1_5yr_socp
```

*توجه:* در لایسنس شخصی GAMS 54.4.0 (`FLP002185`)، حل‌کننده‌های تجاری (Gurobi, CPLEX, MOSEK, BARON) محدودیت سایز دمو دارند و اجرای مستقیم تک‌مرحله‌ای MIQCP (`--TWO_STAGE=0 --SOLVER_MIQCP=gurobi`) نیازمند لایسنس تجاری است.
