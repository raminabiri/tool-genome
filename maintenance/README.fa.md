# نصب و نگهداری داشبورد

در اوبونتو ۲۴٫۰۴ از Python 3.12 استفاده کنید. در ویندوز مسیر را داخل لینوکس WSL2 و در مک داخل ماشین مجازی لینوکس انتخاب کنید. در پوشهٔ سورس، مسیر نصب جداگانه تعیین کنید. فرمان‌ها را بدون sudo اجرا کنید.

برای پروژهٔ قبلی، «وارد کردن پروژهٔ قبلی» را بزنید. مسیر ریشهٔ پروژه را وارد کنید یا از «دیسک‌ها» به پوشهٔ دارای config/project.yaml بروید. مسیر را بررسی کنید و فقط برای پروژهٔ مورد اعتماد گزینهٔ اتصال را تأیید کنید. داده‌ها در محل اصلی باقی می‌مانند و تغییرات بعدی روی همان پروژه انجام می‌شوند.

    BASE="$HOME/Genomepipe-app"
    python3 -m maintenance.manage install --base "$BASE"
    (cd "$BASE/current" && .venv/bin/python -m streamlit run webapp/app.py)

نصب از آخرین کامیت انجام می‌شود. مسیرهای پیش‌فرض پروژه‌ها و دیتابیس‌ها داخل data هستند. در نصب تازه می‌توانید با گزینه‌های زیر دو پوشهٔ والد موجود و مجزا را انتخاب کنید. برای آزمون از پوشهٔ خالی استفاده کنید. نرم‌افزار ممکن است در پوشهٔ پروژه کش بنویسد. مسیرهای مطلق قدیمی خودکار تغییر نمی‌کنند.

    --projects "/path/to/projects" --databases "/path/to/databases"

## به‌روزرسانی

داشبورد را متوقف کنید. در پوشهٔ سورس روی شاخهٔ release/publication-v2 نسخه‌ها و تغییرات را بررسی کنید.

    python3 -m maintenance.manage check
    git status --short
    git fetch origin release/publication-v2
    git log --oneline HEAD..FETCH_HEAD

پس از بررسی و در صورت نبود تغییرات محلی ادامه دهید.

    git merge --ff-only FETCH_HEAD
    python3 -m maintenance.manage install --base "$BASE"

هر نسخه فضای جداگانه می‌گیرد. برای بازگشت به نسخهٔ قبلی فرمان زیر را اجرا و داشبورد را دوباره شروع کنید. داده‌ها بازگردانی نمی‌شوند.

    python3 -m maintenance.manage rollback --base "$BASE"

## بررسی سلامت، پشتیبان و کش

    (cd "$BASE/current" && .venv/bin/python -m maintenance.manage doctor)
    python3 -m maintenance.manage backup --base "$BASE"
    python3 -m maintenance.manage clear-cache --base "$BASE"

پشتیبان فقط شامل تنظیمات داشبورد، نسخه و مسیرهاست. داده‌های پژوهشی را جداگانه پشتیبان بگیرید. فرمان آخر فقط فهرست فایل‌های کش پایتون سه بخش جدید را نشان می‌دهد. برای حذف همان کش پس از بررسی، گزینهٔ --confirm را به فرمان اضافه کنید. مجوز و انتشار نهایی تعیین نشده‌اند.
