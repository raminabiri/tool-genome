# ۱. اجرای پایپ‌لاین

## اجرا
1. داشبورد: `./launch_webapp.sh` ← مرورگر: `http://localhost:8501`
2. خط فرمان:
   `.venv/bin/python run_full_pipeline_phased.py --project helicobacter_pylori --phases 1,2,3,4,5,6,7,9,10,11,12,13`
3. تست‌ها: `.venv/bin/python -m pytest -q`

## فازها (خروجی در `projects/<project>/output/`)
1. Annotation (Bakta)
2. AMR
3. Virulence
4. Toxin-Antitoxin
5. CRISPR-Cas & Defense
6. Mobile Elements
7. MLST
8. Variant Calling (فقط با ژنوم مرجع)
9. Phylogeny
10. Plasmid / HGT
11. Pangenomics
12. PFGE
13. Integration

## قبل از اجرای طولانی
1. `df -h /` ← حداقل ۵۰ گیگ خالی.
2. VPN خاموش یا پایدار.
3. Suspend سیستم خاموش (بند ۴.۱ باگ‌ها).
4. دانلودهای شبانه (`scripts/night_run.sh`) هم‌زمان نباشند.

## پایش
1. لاگ کرش: `projects/<project>/output/logs/pipeline_crash.log`
2. وضعیت: صفحه‌ی Running Status در داشبورد.
