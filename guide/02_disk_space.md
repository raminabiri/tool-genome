# ۲. مدیریت فضای دیسک

## نگه دار (حذف نکن)
1. `tools/bakta_db/extracted/` ← حالت full و فاز ۴ (`pfam.h3m`).
2. `/data/1/databases/bakta_db_light/` ← دیتابیس فعلی annotation.
3. `projects/*/input/` و `output/standardized/` ← ورودی‌ها.
4. فایل‌های `.json`، `.gff3`، `.gbff`، `.faa`، `.fna`، `.ffn`، `.tsv` در `output/annotation/*/`.
5. `.png` ← شکل‌های آماده‌ی مقاله.
6. `.embl` ← فرمت ارسال به ENA.
7. `~/miniforge3/pkgs` ← در محیط‌ها استفاده می‌شود (`conda clean --dry-run` چیزی نشان نداد).
8. `.venv`

## قابل حذف (بررسی‌شده و حذف‌شده در ۲۰۲۶-۱۰-۰۸، فضای خالی: ۲۳۳G)
1. `tools/bakta_db/db.tar.xz` (۳۰G) ← نسخه‌ی فشرده؛ باز‌شده‌اش موجود است.
2. `/data/1/databases/db-light.tar.xz` و `/data/1/databases/parts/` (۲.۶G) ← همین‌طور.
3. `~/.cache/pip` (۰.۷G)
4. `output/annotation/*/genome_*.svg` (۵۹G) ← بدون اینترنت دوباره ساخته می‌شود (فایل ۳).

## بررسی سریع
1. `df -h /`
2. `du -sh projects/* tools/* | sort -rh`
3. هیچ فایل annotation دیگری را پاک نکن مگر مطمئن شوی کد از آن استفاده نمی‌کند:
   `grep -rn "<پسوند>" modules run_full_pipeline_phased.py webapp`
