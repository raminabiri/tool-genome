# ۳. ساخت دوباره‌ی نقشه‌های ژنوم (svg/png)

1. اینترنت لازم نیست. فقط فایل `.json` هر ژنوم لازم است.
2. زمان: حدود ۷ ثانیه برای هر ژنوم.
3. اسکریپت: `scripts/rebuild_genome_maps.sh`
4. دستورها (از `/data/1/genomepipe`):
   1. چند ژنوم: `scripts/rebuild_genome_maps.sh GCA_000234645.4_ASM23464v4_genomic ...`
   2. از فهرست (هر خط یک شناسه): `scripts/rebuild_genome_maps.sh --list ids.txt`
   3. همه با ۴ پردازش (حدود ۴ تا ۵ ساعت): `scripts/rebuild_genome_maps.sh --all 4`
5. خروجی: `projects/<project>/figures/genome_maps/<ID>/`
6. پروژه‌ی دیگر: `PROJECT=pneumo scripts/rebuild_genome_maps.sh ...`
7. خروجی عمداً در `annotation/` نمی‌رود (لاگ اصلی Bakta بازنویسی می‌شد).
