"""Bilingual workspace onboarding. Import registers a directory, never copies it."""
from html import escape
from pathlib import Path

import streamlit as st


TEXT = [
("حاشیه‌نویسی", "نمایش ویژگی‌های ثبت‌شده", "Annotated features"),
("مقاومت دارویی", "گزارش مقاومت", "Resistance reports"),
("بیماری‌زایی", "گزارش عوامل بیماری‌زایی", "Virulence reports"),
("سم و پادسم", "گزارش سامانه‌های سم و پادسم", "Toxin–antitoxin systems"),
("سامانه‌های دفاعی", "گزارش سامانه‌های دفاعی", "CRISPR and defense reports"),
("عناصر متحرک", "گزارش عناصر ژنتیکی متحرک", "Mobile genetic elements"),
("تیپ‌بندی", "اطلاعات تیپ توالی", "Sequence types"),
("تغییرات ژنومی", "گزارش تفاوت‌های توالی", "Sequence differences"),
("تبارشناسی", "نمایش درخت و روابط تبارها", "Trees and lineages"),
("پلاسمید", "گزارش پلاسمید و انتقال افقی", "Plasmid and transfer reports"),
("پان‌ژنوم", "خلاصه ژن‌های مشترک و متغیر", "Core and accessory gene summaries"),
("الگوی باندها", "نمایش الگوی باندها", "Band patterns"),
("ادغام", "نمای یکپارچهٔ گزارش‌ها", "Combined results"),
("ظهور مقاومت", "گزارش ظهور مقاومت", "Resistance emergence reports"),
("مطالعهٔ ارتباط", "گزارش ارتباط‌های آماری", "Statistical associations"),
("مدل زبانی پروتئین", "گزارش مدل پروتئین", "Protein model report"),
("نوترکیبی", "گزارش نوترکیبی", "Recombination report"),
("مقاله", "مشاهدهٔ پیش‌نویس مقاله", "Manuscript draft"),
("کاندیداهای پپتیدی", "گزارش کاندیداهای پپتیدی", "Peptide candidate report"),
]


def tr(en, fa):
    return fa if st.session_state.get("ui_lang", "فارسی") == "فارسی" else en


def language():
    initial = st.query_params.get("lang", "fa")
    if "ui_lang" not in st.session_state:
        st.session_state.ui_lang = "English" if initial == "en" else "فارسی"
    choice = st.segmented_control("Language / زبان", ["فارسی", "English"],
        default=st.session_state.ui_lang, selection_mode="single", required=True, key="language_choice")
    st.session_state.ui_lang = choice
    code = tr("en", "fa")
    if st.query_params.get("lang") != code:
        st.query_params["lang"] = code
    st.markdown("""<style>
    .block-container {padding-top:3.7rem;max-width:1320px}
    .gp-lead {border:1px solid #1a978c44;background:linear-gradient(108deg,#12847d14,#537bda0c);
       padding:1.15rem 1.45rem;border-radius:20px;margin:0 0 .3rem}
    .gp-lead strong {font-size:1.7rem;letter-spacing:-.02em}
    .gp-lead small {color:#16877d;font-weight:700;letter-spacing:.08em}
    .gp-tools {display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,180px),1fr));gap:10px}
    .gp-tile {background:#8194a512;border:1px solid #8194a540;border-radius:13px;
      display:flex;gap:9px;align-items:center;min-height:74px;padding:10px;font-size:.9rem;cursor:help}
    .gp-tile span {font-size:1.35rem;filter:grayscale(1)}
    .gp-tile small {display:block;opacity:.76}
    .gp-tile:focus,.gp-tile:hover {border-color:#13887c;outline-offset:2px}
    [data-testid="stButton"] button {min-height:2.7rem}
    </style>""", unsafe_allow_html=True)
    if code == "fa":
        st.markdown("""<style>
        [data-testid="stMarkdownContainer"] :is(p,h1,h2,h3,li),[data-testid="stWidgetLabel"] p
        {unicode-bidi:plaintext;text-align:start;line-height:1.65}
        .gp-lead,.gp-tools {direction:rtl;text-align:right;line-height:1.8}
        </style>""", unsafe_allow_html=True)


def go(view):
    st.query_params["view"] = view
    st.session_state.view = view
    st.rerun()


def register(base, folder):
    folder = folder.resolve(strict=True)
    base = base.resolve()
    if (not folder.is_dir() or folder == base or folder in base.parents or
            not (folder / "config/project.yaml").is_file()):
        raise ValueError("Select the project root containing config/project.yaml")
    base.mkdir(parents=True, exist_ok=True)
    dest = base / folder.name
    if dest.exists() and dest.resolve() == folder:
        return dest
    dest.symlink_to(folder, target_is_directory=True)
    return dest


def browser(key):
    def set_dir(path):
        st.session_state[key] = str(path)
    if key not in st.session_state:
        st.session_state[key] = str(Path.home())
    st.text_input(tr("Folder on this computer", "مسیر پوشه در این رایانه"), key=key)
    value = st.session_state[key].strip()
    if not value:
        return None
    try:
        here = Path(value).expanduser().resolve(strict=True)
        if not here.is_dir():
            raise NotADirectoryError()
        with st.expander(tr("Browse folders", "انتخاب پوشه از روی دیسک"), expanded=True):
            roots = [Path.home(), Path("/media") / Path.home().name, Path("/mnt"), here.parent]
            cols = st.columns(4)
            for i,(root,label) in enumerate(zip(roots, [tr("Home","خانه"),tr("Drives","دیسک‌ها"),"/mnt",tr("↑ Up","↑ پوشهٔ بالاتر")])):
                cols[i].button(label, key=f"{key}_dir_{i}", disabled=not root.is_dir(),
                               on_click=set_dir,args=(root,),width="stretch")
            choices = sorted(p.name for p in here.iterdir() if not p.name.startswith(".") and p.is_dir())
            if choices:
                sub = st.selectbox(tr("Subfolder", "زیرپوشه"),choices,index=None,
                    placeholder=tr("Choose a folder…","پوشه‌ای انتخاب کنید…"),key=key+"_sub_"+str(here))
                if sub:
                    st.button(tr("Enter folder","ورود به پوشه"),on_click=set_dir,args=(here/sub,),key=key+"_enter")
            st.caption(tr("Selected folder", "پوشهٔ انتخاب‌شده"))
            st.code(str(here), language=None)
        return here
    except (OSError, RuntimeError, ValueError):
        st.warning(tr("Folder unavailable. Edit the path above.", "پوشه در دسترس نیست. مسیر بالا را ویرایش کنید."))
        return None


def choose(view, candidates, base, refresh):
    if st.button(tr("← Overview","بازگشت به صفحهٔ اصلی"),key="back_start"):
        go("home")
    if view == "open_project":
        st.header(tr("Open existing project","باز کردن پروژهٔ موجود"))
        if st.button(tr("Refresh project list","به‌روزرسانی فهرست پروژه‌ها")):
            refresh()
            st.rerun()
        if candidates:
            names = [c[0] for c in candidates]
            last = st.session_state.get("selected_project")
            name = st.selectbox(tr("Registered projects","پروژه‌های ثبت‌شده"), names,
                                index=names.index(last) if last in names else 0)
            if st.button(tr("Open","باز کردن"), type="primary"):
                st.session_state.selected_project = name
                go("home")
        else:
            st.info(tr("No registered projects with inputs. Import a previous folder below.",
                       "هنوز پروژه‌ای با ورودی قابل شناسایی ثبت نشده است. از گزینهٔ زیر استفاده کنید."))
        if st.button(tr("Import previous project","وارد کردن پروژهٔ قبلی")):
            go("import_project")
        return
    st.header(tr("Import previous project","وارد کردن پروژهٔ قبلی"))
    st.write(tr("Choose the project folder containing config/project.yaml. A link keeps files in place.",
                "پوشهٔ اصلی پروژه را انتخاب کنید که فایل config/project.yaml در آن است. فقط یک میان‌بر ساخته می‌شود."))
    folder = browser("import_dir")
    if folder is None:
        return
    if not (folder/"config/project.yaml").is_file():
        st.info(tr("No config/project.yaml here. Choose the project root.", "در این پوشه config/project.yaml پیدا نشد. ریشهٔ پروژه را انتخاب کنید."))
        return
    from modules.core.config import build_context
    try:
        ctx = build_context(folder/"config/project.yaml")
        if not ctx.input_root.is_dir():
            st.warning(tr("Configured input folder is missing.", "پوشهٔ ورودی تعریف‌شده پیدا نشد."))
            return
    except Exception as error:
        st.error(tr("Cannot read project configuration.","تنظیمات پروژه قابل خواندن نیست."))
        st.text(str(error))
        return
    st.warning(tr("Only link trusted projects. Opening a project can write caches. Future changes affect the original folder.",
                  "فقط پروژهٔ مورد اعتماد را متصل کنید. باز کردن پروژه ممکن است فایل کش بسازد. تغییرات بعدی در پوشهٔ اصلی ذخیره می‌شوند."))
    ok = st.checkbox(tr("I confirm this project folder","این مسیر را برای اتصال تأیید می‌کنم"),key="confirm_"+str(folder))
    if st.button(tr("Link project","اتصال پروژه"),type="primary",disabled=not ok):
        try:
            dest = register(base,folder)
        except FileExistsError:
            st.error(tr("Name already registered. Nothing replaced.", "این نام قبلاً ثبت شده است. چیزی جایگزین نشد."))
            return
        except (ValueError,OSError,RuntimeError) as error:
            st.error(str(error))
            return
        refresh()
        st.session_state.selected_project = dest.name
        st.session_state.linked = dest.name
        go("open_project")


def welcome(empty, icons, labels):
    heading = tr("Choose a project", "از اینجا شروع کنید") if empty else tr("Project workspace","مدیریت پروژه‌ها")
    msg = tr("Have a project on another drive? Choose Import previous project.",
             "پروژه‌تان روی دیسک دیگری است؟ «وارد کردن پروژهٔ قبلی» را بزنید.")
    st.markdown(f'<div class="gp-lead"><small>GENOMEPIPE</small><br><strong>{heading}</strong><br>{msg}</div>',unsafe_allow_html=True)
    actions = [("get_genomes",tr("New project","پروژهٔ جدید"),":material/add:"),
               ("open_project",tr("Open existing project","باز کردن پروژهٔ موجود"),":material/folder_open:"),
               ("import_project",tr("Import previous project","وارد کردن پروژهٔ قبلی"),":material/drive_folder_upload:")]
    cols = st.columns(3)
    for col,(view,label,icon) in zip(cols,actions):
        if col.button(label,icon=icon,key="start_"+view,width="stretch",type="primary" if view=="import_project" else "secondary"):
            go(view)
    with st.expander(tr("Step-by-step guide","راهنمای گام‌به‌گام"), expanded=False):
        st.write(tr("1. New project opens the original setup form.\n2. Open lists registered projects.\n3. Import links a previous folder without copying. Select Drives, enter the project folder, check the path, then confirm.\n4. Select the registered project and open it. Hover over an icon for details.",
                    "۱. برای شروع از صفر «پروژهٔ جدید» را انتخاب کنید.\n\n۲. برای پروژهٔ ثبت‌شده «باز کردن پروژهٔ موجود» را بزنید.\n\n۳. برای پوشه‌ای روی دیسک دیگر، «وارد کردن پروژهٔ قبلی» و سپس «دیسک‌ها» را بزنید. وارد پوشهٔ پروژه شوید و مسیر را پیش از اتصال بررسی کنید.\n\n۴. پروژه را از فهرست باز کنید. برای دیدن توضیح ابزار، نشانگر را روی آن نگه دارید."))
    if not empty:
        return
    if st.button(tr("Table Audit · No project required","بررسی جدول · بدون نیاز به پروژه"),icon=":material/table_view:",key="start_audit"):
        go("table_audit")
    st.subheader(tr("Available tools","ابزارهای نرم‌افزار"))
    reason = tr("Open a project with inputs to enable these tools.","برای فعال شدن ابزارهای خاکستری، پروژه‌ای با ورودی قابل شناسایی باز کنید.")
    st.caption(reason)
    tiles = []
    for n,label in labels.items():
        fa,desc,eng = TEXT[n-1]
        tiles.append((icons[n],tr(label,fa),tr(eng,desc),label))
    for label,fa,icon in [("QC Validation","کنترل کیفیت","🔎"),("Report","گزارش","📄"),("ML Prediction","پیش‌بینی","🧠"),("Activity","فعالیت","⏳"),("Settings","تنظیمات پروژه","⚙️")]:
        tiles.append((icon,tr(label,fa),tr(label,fa),label))
    html = "".join(f'<div class="gp-tile" aria-disabled="true" tabindex="0" title="{escape(d)} · {reason}"><span>{i}</span><div>{escape(t)}<small>{escape(tr(d,english))}</small></div></div>' for i,t,d,english in tiles)
    st.markdown('<div class="gp-tools">'+html+'</div>',unsafe_allow_html=True)
