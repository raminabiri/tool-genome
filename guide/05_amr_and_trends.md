# ۵. مقاومت (AMR)، جهش‌ها و روند زمانی-مکانی

## اجزای فاز ۲ (برای هر باکتری)
1. **AMRFinderPlus**: ژن‌های اکتسابی + جهش‌های نقطه‌ای فهرست NCBI.
   1. دیتابیس خودکار پیدا می‌شود (اول از Bakta light). مسیر دلخواه: `export GENOMEPIPE_AMRFINDER_DB=...`
   2. نام ارگانیسم خودکار به نام‌های AMRFinderPlus تبدیل می‌شود (گونه، بعد جنس). اگر پشتیبانی نشود، فقط ژن‌ها بررسی می‌شوند.
   3. اگر شکست بخورد، در لاگ `FAILED` نوشته می‌شود (دیگر بی‌صدا نیست).
2. **abricate + CARD**: حضور ژن (مثل پمپ efflux). حضور ≠ مقاومت؛ در روندها حساب نمی‌شود.
3. **کاتالوگ جهش** (`modules/amr/mutation_catalogs/<Genus_species>/`): جهش‌هایی که AMRFinderPlus ندارد.
4. **کلیدواژه‌ی مکانیسم** روی annotation: efflux، پورین و غیره (`mechanism_hits.tsv`).

## افزودن باکتری جدید به کاتالوگ جهش
1. یک ژنوم مرجع انتخاب کن و مختصات ژن‌ها را از annotation آن بردار (فایل `.tsv` Bakta).
2. `scripts/build_mutation_reference.py --genome REF.fna --gene NAME:CONTIG:START:END:STRAND ... -o <dir>/reference_genes.fna`
3. `catalog.tsv` بنویس (نمونه: `Helicobacter_pylori/catalog.tsv`). ستون‌ها در توضیح بالای `modules/amr/point_mutations.py`.
4. باز ref اشتباه = خطای فوری هنگام بارگذاری (شماره‌گذاری غلط بی‌صدا رد نمی‌شود).
5. شماره‌گذاری را روی داده‌ی واقعی چک کن (فراوانی جهش در موقعیت‌ها با مقالات بخواند).
6. evidence: `established` = در روندها حساب می‌شود؛ `candidate` = فقط با `--include-candidate`.

## اجرا
1. فقط فاز ۲ دوباره (قابل ادامه بعد از قطعی): `.venv/bin/python scripts/rerun_amr.py --project NAME`
2. فقط روندها: `.venv/bin/python run_resistance_trends.py --project NAME [--include-candidate] [--projection-year 2030]`
3. سال و کشور: از `input/metadata/sample_metadata.tsv` (داده‌ی خودت، اولویت دارد) و `biosample_metadata.tsv`.

## خروجی‌ها
1. `output/amr/point_mutation_calls.tsv`: وضعیت هر جایگاه برای هر ژنوم (resistant / wild_type / other_change / missing).
2. `output/epidemiology/epi_metadata.tsv`: سال و کشور هر ژنوم.
3. `output/resistance_trends/prevalence_by_year.tsv`: شیوع هر کلاس دارو × کشور × سال، با بازه‌ی اطمینان ۹۵٪.
4. `output/resistance_trends/trends.tsv`: نسبت شانس سالانه (OR/year)، p، و پیش‌بینی شیوع در سال هدف.
   1. `ALL` = همه‌ی کشورها؛ `ALL_adjusted` = با کنترل اثر کشور (فقط شیب).
   2. حداقل ۳۰ ژنوم و ۴ سال؛ وگرنه در ستون note دلیلش نوشته می‌شود.

## احتیاط‌ها برای مقاله
1. ژنوتیپی است، نه فنوتیپی.
2. ژنوم‌های عمومی نمونه‌ی تصادفی نیستند؛ از `ALL_adjusted` و تحلیل حساسیت استفاده کن.
3. پیش‌بینی بعد از آخرین سال داده = برون‌یابی؛ بازه‌ی اطمینان را گزارش کن.
4. کاتالوگ‌ها را قبل از انتشار یک متخصص بازبینی کند.
