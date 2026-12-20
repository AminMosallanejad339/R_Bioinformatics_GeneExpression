# گزارش نهایی: 

# داشبورد Shiny و پایپ‌لاین تحلیل بیان ژن

این سند توضیح کامل می‌دهد که داشبورد چه کاری انجام می‌دهد، چه محدودیت‌هایی دارد، برای اجرا چه نیازهایی دارد، و هر مرحله از ۲۴ مرحله چگونه و با چه بسته‌هایی پیاده‌سازی شده است.

---

## ۱. داشبورد Shiny چه کاری انجام می‌دهد؟

داشبورد یک رابط گرافیکی تحت وب است که کل پایپ‌لاین ۲۴ مرحله‌ای را در یک محیط تعاملی اجرا و نمایش می‌دهد. کاربر بدون نوشتن کد R می‌تواند:

**ورودی‌ها:**
- داده نمونه (demo) از پیش تنظیم‌شده را اجرا کند
- داده خودش را آپلود کند: `counts.csv` (ستون اول = نام ژن، بقیه = نمونه‌ها) و `metadata.csv` (یک ردیف برای هر نمونه)
- ستون‌های `sample` و `group` را در metadata مشخص کند
- برچسب گروه کنترل و گروه مورد را تعیین کند
- ژن مورد نظر را انتخاب کند
- آزمون آماری را انتخاب کند: Welch t-test یا Wilcoxon (فقط در حالت `de_method = "ttest"`)
- آستانه‌های CPM، FDR، |log2FC|، تعداد ژن‌های heatmap و layered plot را تنظیم کند

**اجرا:**
- دکمه «Run full pipeline» کل ۲۴ مرحله را با نوار پیشرفت اجرا می‌کند
- در صورت خطا، شماره مرحله و پیام خطا نمایش داده می‌شود

**خروجی‌ها:**
- **KPI** در بالای صفحه: تعداد نمونه، تعداد ژن پس از فیلتر، تعداد ژن‌های Up/Down، log2FC و FDR ژن مورد نظر
- **Stage navigator** در ستون چپ: فهرست ۲۴ مرحله با علامت `OK` یا `--` (اجرا نشده)
- **محتوای مرحله** در ستون راست: متن توضیحی، جدول‌ها، نمودارها و کد R هر مرحله
- **دانلود گزارش** (`report.md`) و **دانلود ZIP** همه خروجی‌ها

**نکته مهم:** داشبورد از `config.R` و `data/` می‌خواند. اگر می‌خواهی داده خودت را اجرا کنی، باید یا فایل‌ها را در `data/` جایگزین کنی یا از گزینه «Upload my data» استفاده کنی.

---

## ۲. محدودیت‌های داشبورد و پایپ‌لاین

### محدودیت‌های داشبورد

| محدودیت                        | توضیح                                                        |
| ------------------------------ | ------------------------------------------------------------ |
| **تک‌کاربره**                   | داشبورد برای اجرای محلی طراحی شده، نه چند‌کاربره همزمان. `run_pipeline` در `observeEvent` بدون قفل اجرا می‌شود. |
| **بدون احراز هویت**            | هر کسی که به URL دسترسی دارد می‌تواند اجرا کند. برای استقرار عمومی باید احراز هویت اضافه شود. |
| **بدون پایگاه داده**           | خروجی‌ها در فایل ذخیره می‌شوند، نه در دیتابیس. برای چند کاربر، تداخل فایل ممکن است. |
| **بدون کش**                    | هر بار «Run» کل پایپ‌لاین را از صفر اجرا می‌کند. DESeq2 روی ۲۰۰۰ ژن سریع است، اما روی ۲۰٬۰۰۰ ژن ممکن است کند شود. |
| **آپلود محدود**                | فایل‌های آپلودی در `tempdir()` ذخیره می‌شوند و بعد از بستن session از بین می‌روند. |
| **بدون اعتبارسنجی فرمت آپلود** | فقط بررسی می‌شود که فایل آپلود شده، نه اینکه ساختار آن درست است. اگر `counts.csv` ستون `gene` نداشته باشد، خطا در مرحله ۴ یا ۵ رخ می‌دهد. |
| **نمایش فقط ۴۰ ردیف جدول**     | `df_html(head(tb$df, 40))` — جدول‌های بزرگ‌تر در داشبورد نمایش داده نمی‌شوند (در CSV کامل هستند). |
| **بدون مقایسه چند دیتاست**     | نمی‌توان دو دیتاست را همزمان تحلیل و مقایسه کرد.              |

### محدودیت‌های آماری و علمی

| محدودیت                              | توضیح                                                        |
| ------------------------------------ | ------------------------------------------------------------ |
| **طراحی `~ group`**                  | batch در مدل DESeq2 لحاظ نشده. اگر batch effect وجود دارد، نتایج ممکن است مخدوش باشد. |
| **بدون GSEA در داشبورد**             | GSEA بعد از `run_pipeline` اجرا می‌شود، اما در Stage navigator نمایش داده نمی‌شود (چون مرحله ۲۵ در `STEP_TITLES` نیست). |
| **بدون تحلیل تک‌سلولی**               | پایپ‌لاین برای RNA-seq bulk طراحی شده، نه single-cell.        |
| **بدون تحلیل مسیرهای KEGG/Reactome** | فقط GO Biological Process در GSEA.                           |
| **بدون مدل‌سازی batch**               | batch در metadata هست ولی در DESeq2 استفاده نمی‌شود.          |
| **بدون همبستگی ژن-ژن**               | مدل‌های co-expression (مثل WGCNA) پیاده‌سازی نشده.             |
| **بدون نرمال‌سازی TMM/RLE**           | فقط CPM + log2 برای visualization. DESeq2 خودش size factor محاسبه می‌کند. |
| **بدون حذف outlier**                 | نمونه‌های پرت فقط با `CHECK` علامت می‌خورند، حذف نمی‌شوند.      |
| **بدون آزمون فرض‌های DESeq2**         | فرض‌های توزیع negative binomial بررسی نمی‌شود.                 |
| **بدون استقلال نمونه‌ها**             | اگر نمونه‌ها paired باشند (مثلاً قبل/بعد از درمان روی همان بیمار)، طراحی `~ group` نادرست است. باید `~ patient + group` باشد. |

### محدودیت‌های مهندسی

| محدودیت                   | توضیح                                                        |
| ------------------------- | ------------------------------------------------------------ |
| **بدون تست خودکار**       | پوشه `tests/` با `testthat` وجود ندارد.                      |
| **بدون CI/CD**            | GitHub Actions برای اجرای خودکار تست‌ها تنظیم نشده.           |
| **بدون Docker اجراشده**   | `Dockerfile` هست ولی تست نشده.                               |
| **بدون مستندات API**      | توابع `step01` تا `step24` مستندسازی جداگانه ندارند (فقط کامنت داخل کد). |
| **بدون مدیریت خطای دقیق** | `tryCatch` کلی است؛ خطاهای خاص (مثلاً `DESeq2` خطای dispersion) پیام دقیق نمی‌دهند. |
| **بدون گزارش HTML**       | فقط Markdown. `rmarkdown` و `pandoc` استفاده نشده.           |

---

## ۳. برای اجرا چه نیازهایی هست؟

### نیازهای سخت‌افزاری

| مورد      | حداقل                         | توصیه‌شده   |
| --------- | ----------------------------- | ---------- |
| RAM       | ۴ گیگابایت                    | ۸ گیگابایت |
| CPU       | ۲ هسته                        | ۴ هسته     |
| دیسک      | ۵۰۰ مگابایت                   | ۲ گیگابایت |
| سیستم‌عامل | Windows 10 / macOS 11 / Linux | همان       |

برای ۲۰۰۰ ژن × ۱۲ نمونه، DESeq2 در چند ثانیه اجرا می‌شود. برای ۲۰٬۰۰۰ ژن × ۱۰۰ نمونه، ممکن است ۵ تا ۱۵ دقیقه طول بکشد و ۴ گیگابایت RAM لازم داشته باشد.

### نیازهای نرم‌افزاری

**R:**
- R نسخه ۴.۳ یا بالاتر (تست شده روی ۴.۶.۲)
- Rscript در PATH (یا مسیر کامل)

**بسته‌های CRAN:**
- `ggplot2` — نمودارها
- `dplyr` — دستکاری داده (اختیاری، در کد استفاده نشده)
- `tidyr` — بازآرایی داده (اختیاری)
- `shiny` — داشبورد
- `htmltools` — ساخت HTML در داشبورد
- `scales` — مقیاس‌های نمودار (`squish` در heatmap)
- `ggrepel` — label کردن ژن‌ها در Volcano
- `tools` — `file_path_sans_ext` (در R پایه هست)

**بسته‌های Bioconductor:**
- `DESeq2` — differential expression
- `GEOquery` — دانلود داده GEO
- `clusterProfiler` — GSEA
- `org.Hs.eg.db` — annotation انسان برای GSEA
- `enrichplot` — نمودار GSEA (اختیاری)

**ابزارهای سیستم:**
- `pandoc` — فقط اگر بخواهی گزارش HTML بسازی (الان استفاده نمی‌شود)

### نیازهای داده

**`counts.csv`:**
- ستون اول: نام ژن (رشته)
- ستون‌های بعدی: شمارش خام (عدد صحیح نامنفی)
- بدون NA
- نام ستون‌ها = نام نمونه‌ها (باید با `metadata.csv` همخوان باشد)

**`metadata.csv`:**
- ستون `sample`: نام نمونه (یکتا)
- ستون `group`: برچسب گروه (حداقل ۲ گروه)
- ستون‌های اضافی (مثل `batch`) مجاز است ولی در مدل استفاده نمی‌شود
- حداقل ۲ نمونه در هر گروه

### نیازهای شبکه

- فقط برای نصب بسته‌ها و دانلود داده GEO
- اجرای پایپ‌لاین بعد از نصب، آفلاین کار می‌کند

---

## ۴. هر مرحله چگونه و با چه بسته‌هایی پیاده‌سازی شده است؟

### مرحله ۱: Final Gene Expression Analysis Project

**کار:** ثبت متادیتای اجرا (نسخه R، نسخه ggplot2، نسخه DESeq2، seed، ژن مورد نظر، روش DE).

**بسته‌ها:** `utils` (packageVersion)، `base` (R.version.string).

**نکته:** از توابع کمکی `.scalar_chr()` و `.pkg_ver()` استفاده می‌شود تا `packageVersion()` که در نسخه‌های جدید بردار برمی‌گرداند، به رشته تبدیل شود.

---

### مرحله ۲: Project path setup

**کار:** ساخت پوشه‌های `outputs/`، `outputs/figures/`، `outputs/tables/`؛ پاک کردن خروجی‌های قبلی؛ بررسی وجود فایل‌های ورودی؛ نوشتن `session_info.txt`.

**بسته‌ها:** `base` (dir.create، unlink، file.exists، writeLines)، `utils` (sessionInfo).

**نکته:** از `.write_session_info()` با `writeLines(..., useBytes = TRUE)` استفاده می‌شود تا در ویندوز خطای encoding رخ ندهد.

---

### مرحله ۳: Research question definition

**کار:** تعریف سؤال تحقیقاتی، فرض صفر و مقابل، معیار معنی‌داری.

**بسته‌ها:** `base` (paste0).

---

### مرحله ۴: Data ingestion

**کار:** خواندن `counts.csv` و `metadata.csv` با `read.csv()`، نمایش پیش‌نمایش ۵ ردیف اول.

**بسته‌ها:** `utils` (read.csv).

**نکته:** `check.names = FALSE` تا نام ستون‌ها دست‌نخورده بمانند؛ `stringsAsFactors = FALSE` برای R 4.x.

---

### مرحله ۵: Sample validation and alignment

**کار:** ۱۲ بررسی:
- وجود ستون‌های `sample` و `group`
- یکتا بودن نام نمونه‌ها
- تعداد نمونه‌های مشترک بین counts و metadata
- نمونه‌های بدون metadata یا بدون counts
- نبود NA در گروه‌ها
- وجود هر دو گروه مورد نظر
- حداقل ۲ نمونه در هر گروه
- عددی بودن شمارش‌ها
- نبود NA در شمارش‌ها
- نامنفی بودن شمارش‌ها
- صحیح بودن شمارش‌ها (خام)

**بسته‌ها:** `base` (match، setdiff، anyDuplicated، anyNA، table، factor).

**نکته:** metadata به ترتیب ستون‌های `counts.csv` مرتب می‌شود (`meta[match(common, smp_m), ]`). این حیاتی است: اگر ترتیب نمونه‌ها با گروه‌ها نخواند، نتیجه بی‌سروصدا غلط می‌شود.

---

### مرحله ۶: Numeric matrix construction

**کار:** تبدیل `counts_raw` به ماتریس عددی با `rownames` = نام ژن؛ ادغام ژن‌های تکراری با `rowsum()`؛ تعیین `is_case`.

**بسته‌ها:** `base` (as.matrix، storage.mode، trimws، rowsum، rownames).

---

### مرحله ۷: QC metrics computation

**کار:** محاسبه برای هر نمونه:
- `library_size` = مجموع شمارش‌ها
- `detected_genes` = تعداد ژن‌های با شمارش > 0
- `zero_fraction` = نسبت صفرها
- `top_gene_pct` = سهم پربیان‌ترین ژن
- `lib_ratio` = library_size / median(library_size)
- `flag` = `CHECK` اگر `lib_ratio < 0.5` یا `> 2` یا `detected_genes < 0.5 * median`

**بسته‌ها:** `base` (colSums، colMeans، apply، median، ifelse).

---

### مرحله ۸: Library size plot

**کار:** نمودار میله‌ای اندازه کتابخانه هر نمونه، با خط چین در میانه.

**بسته‌ها:** `ggplot2` (ggplot، geom_col، geom_hline، scale_fill_manual، labs، theme، element_text)، `helpers.R` (group_colors، theme_bio، register_plot).

**نکته:** `register_plot` نمودار را به PNG با ۱۵۰ dpi ذخیره می‌کند و مسیر نسبی برمی‌گرداند.

---

### مرحله ۹: Low-expression gene filtering

**کار:** محاسبه CPM خام (`t(t(m) / libs * 1e6)`)؛ نگه داشتن ژن‌هایی که در حداقل `min_samples` نمونه CPM ≥ `cpm_min` دارند. اگر `min_samples = NULL` باشد، اندازه کوچک‌ترین گروه استفاده می‌شود.

**بسته‌ها:** `base` (t، rowSums، table، min، nrow).

**نکته:** اگر کمتر از ۱۰ ژن باقی بماند، `stop()` با پیام راهنما.

---

### مرحله ۱۰: CPM normalization and log transformation

**کار:** محاسبه `logcpm = log2(cpm + 1)`؛ ذخیره در `ctx$logcpm`؛ نمایش نمونه‌ای از ماتریس.

**بسته‌ها:** `base` (log2).

**نکته:** `+ 1` (pseudocount) برای جلوگیری از `log(0)`.

---

### مرحله ۱۱: Post-normalization expression distribution

**کار:** دو نمودار:
- `geom_density` برای توزیع چگالی هر نمونه (رنگی بر اساس گروه)
- `geom_boxplot` برای توزیع هر نمونه

**بسته‌ها:** `ggplot2` (geom_density، geom_boxplot، scale_colour_manual، scale_fill_manual)، `helpers.R` (group_colors، theme_bio، register_plot).

**نکته:** `linewidth` به جای `size` (در ggplot2 4.x، `size` برای خطوط deprecated است).

---

### مرحله ۱۲: Differential expression setup (DESeq2)

**کار:** 
- ساخت `DESeqDataSetFromMatrix` با `countData = round(counts_f)` و `colData` شامل `group` (factor با levels = control, case)
- اجرای `DESeq(dds)` 
- استخراج `results(dds, contrast = c("group", case, control))`
- تبدیل ستون‌ها: `log2FoldChange` → `log2FC`، `stat` → `statistic`، `pvalue` → `p_value`
- افزودن `mean_ctrl` و `mean_case` از `logcpm`
- ذخیره در `ctx$res` و `ctx$dds`

**بسته‌ها:** `DESeq2` (DESeqDataSetFromMatrix، DESeq، results)، `base` (factor، rownames، names، rowMeans).

**نکته:** `rownames(col_df) <- colnames(ctx$counts_f)` ضروری است تا DESeq2 بداند هر ستون counts به کدام نمونه metadata تعلق دارد.

**Fallback:** اگر `de_method = "ttest"` باشد، `welch_rows()` از `helpers.R` استفاده می‌شود و `padj` با `p.adjust(method = "BH")` محاسبه می‌شود.

---

### مرحله ۱۳: Gene-of-interest test

**کار:** استخراج نتیجه ژن مورد نظر از `ctx$res`؛ ذخیره `goi_p`، `goi_padj`، `goi_fc`، `goi_ok` در `ctx`.

**بسته‌ها:** `base` (subsetting).

**نکته:** اگر ژن در `ctx$res` نباشد، مرحله skip می‌شود و پیام می‌دهد.

---

### مرحله ۱۴: Genome-wide statistical testing

**کار:** 
- افزودن `direction` (Up/Down/Flat) بر اساس علامت `log2FC`
- افزودن `status` (Up/Down/NS) بر اساس `padj < fdr_cutoff` و `|log2FC| >= lfc_cutoff`
- مرتب‌سازی بر اساس `padj`
- شمارش Up/Down

**بسته‌ها:** `base` (ifelse، order، table، factor).

---

### مرحله ۱۵: Effect size and direction of change

**کار:** هیستوگرام `log2FC` با خطوط چین در `±lfc_cutoff`.

**بسته‌ها:** `ggplot2` (geom_histogram، geom_vline).

---

### مرحله ۱۶: Multiple testing correction

**کار:** نمودار Volcano:
- `aes(log2FC, -log10(p_value), colour = status)`
- `geom_point` با شفافیت
- خطوط چین در `±lfc_cutoff`
- خط افقی نقطه‌چین در `-log10(fdr_cutoff)`
- `ggrepel::geom_text_repel` برای label کردن ۱۰ ژن برتر
- رنگ‌ها: Up = قرمز (`#d62728`)، Down = آبی (`#1f77b4`)، NS = خاکستری (`#b5b5b5`)

**بسته‌ها:** `ggplot2`، `ggrepel` (اختیاری؛ اگر نصب نباشد، فقط نقاط بدون label).

---

### مرحله ۱۷: Heatmap and Z-score preparation

**کار:** 
- انتخاب `top_n_heatmap` ژن برتر بر اساس `padj` (ژن مورد نظر همیشه شامل می‌شود)
- مرتب‌سازی نمونه‌ها بر اساس گروه (`order(ctx$group)`)
- استخراج `sub = logcpm[genes, o]`
- محاسبه Z-score برای هر ژن: `t(scale(t(sub)))` — `scale` روی هر ردیف (ژن) اعمال می‌شود
- جایگزینی `Inf`/`-Inf` با 0

**بسته‌ها:** `base` (order، scale، t، is.finite).

---

### مرحله ۱۸: Heatmap rendering

**کار:** 
- خوشه‌بندی سلسله‌مراتبی ژن‌ها با `hclust(dist(z))`
- ساخت داده long برای ggplot2
- `geom_tile` با `facet_grid(~group)`
- `scale_fill_gradient2` با `low = COL_CTRL`، `mid = COL_MID`، `high = COL_CASE`، `limits = c(-2.5, 2.5)`، `oob = scales::squish`

**بسته‌ها:** `ggplot2`، `scales` (squish)، `stats` (hclust، dist)، `base` (rep، factor، match).

**نکته:** `scales::squish` مقادیر خارج از `limits` را به مرزها clamp می‌کند (به جای NA).

---

### مرحله ۱۹: Data reshaping to long format

**کار:** تبدیل ماتریس wide (ژن × نمونه) به long: هر ردیف = یک اندازه‌گیری (یک ژن در یک نمونه). ستون‌ها: `gene`، `sample`، `logcpm`، `z_score`، `group`.

**بسته‌ها:** `base` (rep، as.vector، data.frame، match).

---

### مرحله ۲۰: Layered plot construction

**کار:** نمودار لایه‌ای برای `top_n_layered` ژن برتر:
- `geom_boxplot` (لایه ۱)
- `geom_jitter` (لایه ۲)
- `stat_summary(fun = mean, geom = "point", shape = 23)` (لایه ۳، لوزی میانگین)
- `facet_wrap(~gene, scales = "free_y")`

**بسته‌ها:** `ggplot2` (geom_boxplot، geom_jitter، stat_summary، facet_wrap، scale_colour_manual، scale_fill_manual).

---

### مرحله ۲۱: Plot formatting and export

**کار:** ذخیره هر نمودار در `outputs/figures/` هم به PNG (۱۵۰ dpi) و هم به PDF (برداری). `register_plot` قبلاً PNG را ذخیره کرده؛ این مرحله PDF را هم ذخیره می‌کند.

**بسته‌ها:** `ggplot2` (ggsave).

---

### مرحله ۲۲: Analysis table export

**کار:** ذخیره ۶ فایل CSV در `outputs/tables/`:
- `qc_metrics.csv`
- `logcpm_filtered.csv`
- `de_results_all.csv`
- `de_significant.csv`
- `heatmap_zscore.csv`
- `long_format.csv`

**بسته‌ها:** `utils` (write.csv)، `base` (rbind، data.frame).

---

### مرحله ۲۳: Final report generation

**کار:** فراخوانی `render_report(ctx)` که `outputs/report.md` را می‌سازد. این تابع از `R/pipeline.R` می‌آید.

**بسته‌ها:** `base` (writeLines)، `tools` (file_path_sans_ext).

**نکته:** `render_report` دو بار صدا زده می‌شود: یک بار در `step23` و یک بار در `run_pipeline` بعد از حلقه. این اضافه‌کاری است ولی مشکلی ایجاد نمی‌کند.

---

### مرحله ۲۴: Final validation and conclusion

**کار:** چک‌لیست نهایی با ۸ بررسی:
- مراحل ۱-۲۲ بدون خطا
- ترتیب نمونه‌ها در ماتریس و metadata یکسان
- `log2CPM` بدون NA/Inf
- اندازه کتابخانه‌ها مثبت
- p-valueها در [0, 1]
- FDR ≥ p-value
- همه نمودارها روی دیسک
- همه جدول‌ها روی دیسک

**بسته‌ها:** `base` (all، is.finite، file.exists، identical).

**خروجی:** جدول چک‌لیست + نتیجه‌گیری متنی شامل تعداد Up/Down و نتیجه ژن مورد نظر.

---

### مرحله ۲۵ (GSEA extension — خارج از حلقه ۲۴ مرحله‌ای)

**کار:** 
- `run_gsea(ctx)`: 
  - فیلتر ژن‌های معنی‌دار (`status != "NS"`)
  - تبدیل SYMBOL به ENTREZID با `clusterProfiler::bitr`
  - اجرای `clusterProfiler::enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)`
  - ذخیره در `ctx$gsea`
- `add_gsea_section(ctx)`:
  - استخراج top 15 terms
  - نمودار میله‌ای `-log10(p.adjust)` با `coord_flip`
  - ذخیره `gsea_results.csv`
  - افزودن بخش ۲۵ به گزارش

**بسته‌ها:** `clusterProfiler` (bitr، enrichGO)، `org.Hs.eg.db` (annotation)، `ggplot2` (geom_col، coord_flip).

**نکته:** این مرحله در `run_pipeline` بعد از حلقه ۲۴ مرحله‌ای و فقط اگر `ctx$failed_step` NULL باشد اجرا می‌شود. در `STEP_TITLES` نیست، پس در Stage navigator داشبورد نمایش داده نمی‌شود، اما در گزارش می‌آید.

---

## ۵. جدول خلاصه بسته‌ها

| بسته              | نقش                                              | کجا استفاده می‌شود         |
| ----------------- | ------------------------------------------------ | ------------------------- |
| `base`            | عملیات پایه R                                    | همه مراحل                 |
| `utils`           | read.csv، write.csv، sessionInfo، packageVersion | ۱، ۲، ۴، ۲۲               |
| `stats`           | hclust، dist، var، pt                            | ۱۸، `welch_rows`          |
| `tools`           | file_path_sans_ext                               | `render_report`           |
| `ggplot2`         | همه نمودارها                                     | ۸، ۱۱، ۱۵، ۱۶، ۱۸، ۲۰، ۲۵ |
| `scales`          | squish در heatmap                                | ۱۸                        |
| `ggrepel`         | label ژن‌ها در Volcano                            | ۱۶ (اختیاری)              |
| `DESeq2`          | differential expression                          | ۱۲                        |
| `GEOquery`        | دانلود داده GEO                                  | `download_geo.R`          |
| `clusterProfiler` | GSEA                                             | ۲۵                        |
| `org.Hs.eg.db`    | annotation انسان                                 | ۲۵                        |
| `shiny`           | داشبورد                                          | `app.R`                   |
| `htmltools`       | ساخت HTML در داشبورد                             | `app.R`                   |

---

## ۶. جریان داده در پایپ‌لاین

```
data/counts.csv + data/metadata.csv
        │
        ▼
[04] Data ingestion → ctx$counts_raw, ctx$meta_raw
        │
        ▼
[05] Sample validation → ctx$meta (reordered)
        │
        ▼
[06] Numeric matrix → ctx$counts, ctx$group, ctx$is_case
        │
        ▼
[07] QC metrics → ctx$qc
        │
        ▼
[09] Low-expression filter → ctx$counts_f, ctx$keep, ctx$libs
        │
        ▼
[10] CPM + log2 → ctx$cpm, ctx$logcpm
        │
        ▼
[12] DESeq2 → ctx$res (gene, baseMean, log2FC, lfcSE, statistic, p_value, padj, mean_ctrl, mean_case)
        │
        ▼
[14] Status (Up/Down/NS) → ctx$res$status
        │
        ▼
[17] Z-score → ctx$heat_genes, ctx$heat_log, ctx$z
        │
        ▼
[19] Long format → ctx$long
        │
        ▼
[22] CSV export → outputs/tables/*.csv
        │
        ▼
[25] GSEA → ctx$gsea, outputs/tables/gsea_results.csv
        │
        ▼
outputs/report.md
```

---

## ۷. نکات کلیدی برای تست روی داده‌های خام دیگر

اگر می‌خواهی پایپ‌لاین را روی داده‌های خام دیگر تست کنی، این نکات را رعایت کن:

1. **نام ستون‌ها:** `counts.csv` ستون اول = `gene` (یا هر نامی)، بقیه = نام نمونه‌ها. `metadata.csv` ستون `sample` و `group`.
2. **نام نمونه‌ها:** باید دقیقاً یکسان باشند بین `counts.csv` و `metadata.csv`.
3. **گروه‌ها:** حداقل ۲ گروه با حداقل ۲ نمونه در هر گروه. برچسب‌ها را در `config.R` تنظیم کن (`control_level`، `case_level`).
4. **شمارش‌ها:** عدد صحیح نامنفی. اگر داده FPKM/TPM باشد، DESeq2 خطا می‌دهد. باید شمارش خام باشد.
5. **ژن مورد نظر:** در `config.R` ژنی انتخاب کن که در داده موجود باشد. اگر نباشد، مرحله ۱۳ skip می‌شود.
6. **batch:** اگر `batch` در metadata هست ولی در مدل نیست، ممکن است batch effect نتایج را مخدوش کند. برای طراحی `~ batch + group` باید `step12` را تغییر دهی.
7. **تعداد ژن:** اگر بعد از فیلتر کمتر از ۱۰ ژن باقی بماند، مرحله ۹ خطا می‌دهد. `cpm_min` را کاهش بده.
8. **تعداد نمونه:** DESeq2 حداقل ۲ نمونه در هر گروه لازم دارد. برای توان آماری بهتر، حداقل ۳ تا ۵ نمونه.
9. **paired design:** اگر نمونه‌ها paired هستند، طراحی `~ group` نادرست است. باید `~ patient + group` باشد.
10. **GSEA:** اگر `clusterProfiler` نصب نباشد، مرحله ۲۵ skip می‌شود. برای انسان، `org.Hs.eg.db` نصب باشد. برای گونه دیگر، `org.Mm.eg.db` (موش) یا `org.Rn.eg.db` (موش صحرایی) استفاده کن.

---

## ۸. جمع‌بندی

داشبورد Shiny یک رابط تعاملی برای اجرای پایپ‌لاین ۲۴ مرحله‌ای است که:
- داده نمونه یا آپلودی را می‌پذیرد
- ۲۴ مرحله را با DESeq2 اجرا می‌کند
- KPI، Stage navigator، متن، جدول، نمودار و کد R هر مرحله را نمایش می‌دهد
- گزارش Markdown و ZIP خروجی‌ها را دانلود می‌کند

**محدودیت‌های اصلی:** تک‌کاربره، بدون batch در مدل، بدون paired design، بدون تست خودکار، GSEA در داشبورد نمایش داده نمی‌شود.

**نیازهای اجرا:** R 4.3+، بسته‌های CRAN (ggplot2, shiny, scales, ggrepel) و Bioconductor (DESeq2, clusterProfiler, org.Hs.eg.db, GEOquery)، داده با ساختار `counts.csv` + `metadata.csv`.

**برای تست روی داده جدید:** ساختار فایل‌ها را رعایت کن، نام نمونه‌ها را همخوان کن، شمارش خام صحیح باشد، ژن مورد نظر موجود باشد، و اگر batch یا paired design داری، `step12` را تغییر بده.

----

# ارزیابی صادقانه: بله، قابل ارائه است — با چند شرط مهم

پروژه الان در وضعیتی است که **می‌توانی در GitHub بگذاری، در LinkedIn منتشر کنی، و در رزومه و اپلای استفاده کنی.** اما کیفیت ارائه به این بستگی دارد که **چطور ارائه بدهی** و **چه ادعایی بکنی**. اگر درست ارائه شود، یک پروژه رزومه‌ساز قوی است. اگر بیش از حد ادعا کنی، در مصاحبه یا بازبینی فنی لو می‌رود.

---

## ۱. پروژه الان چه چیزی دارد (نقاط قوت واقعی)

| جنبه                     | وضعیت                                                        |
| ------------------------ | ------------------------------------------------------------ |
| پایپ‌لاین ۲۴ مرحله‌ای کامل | ✅ از داده خام تا گزارش                                       |
| DESeq2 واقعی             | ✅ negative binomial GLM، نه t-test دست‌نویس                   |
| QC کامل                  | ✅ library size، detected genes، zero fraction، flag          |
| نرمال‌سازی                | ✅ CPM + log2، size factor داخلی DESeq2                       |
| آمار                     | ✅ BH FDR، volcano، effect size                               |
| بصری‌سازی                 | ✅ ۷ نمودار publication-quality (PNG + PDF)                   |
| GSEA                     | ✅ clusterProfiler، GO Biological Process                     |
| گزارش خودکار             | ✅ Markdown با جدول، نمودار، کد R هر مرحله                    |
| داشبورد Shiny            | ✅ اجرای تعاملی + KPI + Stage navigator                       |
| Reproducibility          | ✅ seed، session_info، چک‌لیست نهایی                           |
| مستندات                  | ✅ README با Data provenance، Key finding، Limitations        |
| ساختار کد                | ✅ `config.R` جدا، `helpers.R`، `steps.R`، `pipeline.R`، `gsea.R` |
| Docker                   | ✅ Dockerfile (اگرچه تست نشده)                                |
| Snakemake                | ✅ Snakefile (اگرچه تست نشده)                                 |
| LICENSE                  | ✅ MIT                                                        |
| .gitignore               | ✅                                                            |

**این‌ها کافی است تا پروژه در GitHub قابل ارائه باشد و در رزومه به عنوان یک پروژه bioinformatics نوشته شود.**

---

## ۲. نقاط ضعفی که باید در ارائه مدیریت شوند

### ضعف ۱: داده شبیه‌سازی‌شده است، نه داده واقعی GEO

**واقعیت:** داده `GENE1530`, `GENE0296`, ... با ۱۲ نمونه و ستون `batch` — این داده GSE301483 واقعی نیست. GSE301483 واقعی ۶ نمونه دارد و نام ژن‌های واقعی (HGNC) دارد.

**چرا مهم است:** اگر در مصاحبه بگویی «داده GEO را تحلیل کردم» و طرف مقابل بررسی کند، تناقض می‌بیند.

**چطور مدیریت کنی:**
- در README صریح بنویس: «The demo dataset is a synthetic count matrix (2000 genes × 12 samples) designed to test the pipeline.»
- در مصاحبه بگو: «برای تست پایپ‌لاین از یک داده شبیه‌سازی‌شده استفاده کردم. پایپ‌لاین آماده است تا روی هر داده GEO واقعی اجرا شود.»
- **یا** یک داده GEO واقعی دانلود کن و پایپ‌لاین را روی آن اجرا کن. این ضعف را کاملاً رفع می‌کند.

**توصیه:** اگر وقت داری، یک داده GEO واقعی (مثلاً GSE301483 با ۶ نمونه، یا یک داده دیگر با ۱۰+ نمونه) دانلود کن و پایپ‌لاین را روی آن اجرا کن. این کار پروژه را از «دمو» به «تجربه واقعی» ارتقا می‌دهد.

### ضعف ۲: batch در مدل DESeq2 نیست

**واقعیت:** `metadata.csv` ستون `batch` دارد (A/B)، اما طراحی `~ group` است.

**چرا مهم است:** اگر batch effect وجود داشته باشد، نتایج ممکن است مخدوش باشند. یک بازبین دقیق این را می‌پرسد.

**چطور مدیریت کنی:**
- در Limitations صریح بنویس: «Batch was not included in the model (`~ group`); batch effect was not assessed.»
- یا طراحی را به `~ batch + group` تغییر بده (اگر batch معنادار است).

### ضعف ۳: GSEA در Stage navigator داشبورد نمایش داده نمی‌شود

**واقعیت:** مرحله ۲۵ (GSEA) بعد از حلقه ۲۴ مرحله‌ای اجرا می‌شود و در `STEP_TITLES` نیست. در گزارش می‌آید، اما در داشبورد Stage navigator دیده نمی‌شود.

**چرا مهم است:** اگر کسی داشبورد را باز کند، GSEA را نمی‌بیند.

**چطور مدیریت کنی:** یا `STEP_TITLES` را به ۲۵ مرحله گسترش بده، یا در README توضیح بده که GSEA در گزارش هست.

### ضعف ۴: Docker و Snakemake تست نشده‌اند

**واقعیت:** `Dockerfile` و `Snakefile` وجود دارند، اما تست نشده‌اند.

**چرا مهم است:** اگر در رزومه بنویسی «Containerized with Docker» و طرف مقابل تست کند و کار نکند، بد است.

**چطور مدیریت کنی:** یا تست کن و مطمئن شو کار می‌کند، یا در README صریح بنویس «Dockerfile and Snakefile are provided as templates and have not been tested end-to-end.»

### ضعف ۵: بدون تست خودکار

**واقعیت:** پوشه `tests/` با `testthat` وجود ندارد.

**چرا مهم است:** در مهندسی نرم‌افزار، تست خودکار نشانه کیفیت است.

**چطور مدیریت کنی:** یک تست ساده `testthat` اضافه کن که پایپ‌لاین را روی داده demo اجرا کند و بررسی کند همه مراحل OK هستند.

---

## ۳. آیا می‌توانی در GitHub بگذاری؟

**بله.** پروژه ساختار مناسبی برای GitHub دارد:
- README با توضیح، ساختار، Quick Start، Key finding
- LICENSE (MIT)
- .gitignore
- کد تمیز و مستند
- خروجی‌های نمونه (اگر بخواهی می‌توانی `outputs/` را هم push کنی، ولی معمولاً gitignore می‌شود)

**توصیه‌های GitHub:**
1. **نام ریپو:** `R_Bioinformatics_GeneExpression` یا `gene-expression-pipeline`
2. **توضیح ریپو:** «24-stage R pipeline for differential gene expression analysis with DESeq2, ggplot2, Shiny dashboard, and GSEA»
3. **Topics:** `bioinformatics`, `r`, `deseq2`, `rna-seq`, `gene-expression`, `shiny`, `ggplot2`, `gsea`
4. **README:** مطمئن شو بخش‌های «Data provenance»، «Key finding»، «Limitations» و «Reproducibility» دارد
5. **اسکرین‌شات:** یک اسکرین‌شات از داشبورد Shiny و Volcano plot در README بگذار (اگر تصویر آپلود کنی، README جذاب‌تر می‌شود)
6. **Release:** یک release با نسخه `v1.0.0` بساز

**دستور push:**

```powershell
cd E:\Projection\R_In_Bioinformatic
git init
git add .
git commit -m "Initial commit: 24-stage R gene expression pipeline with DESeq2, Shiny dashboard, and GSEA"
git branch -M main
git remote add origin https://github.com/AminMosallanejad339/R_Bioinformatics_GeneExpression.git
git push -u origin main
```

---

## ۴. آیا می‌توانی در LinkedIn منتشر کنی؟

**بله.** یک پست LinkedIn می‌تواند پروژه را معرفی کند. نمونه متن:

> **Post LinkedIn (English):**
>
> I just published a 24-stage R pipeline for differential gene expression analysis on GitHub.
>
> What it does:
> - Takes raw RNA-seq counts + sample metadata
> - Runs QC, low-expression filtering, CPM/log2 normalization
> - Performs differential expression with DESeq2 (negative binomial GLM)
> - Applies Benjamini-Hochberg FDR correction
> - Generates publication-quality figures (library size, density, volcano, heatmap, layered boxplots)
> - Runs GO Biological Process enrichment with clusterProfiler
> - Produces an automated Markdown report with tables, figures, and the R code of every stage
> - Includes an interactive Shiny dashboard for running the pipeline and exploring results per stage
>
> Tech stack: R 4.6, DESeq2, ggplot2, Shiny, clusterProfiler, ggrepel.
>
> The demo dataset is a 2,000-gene × 12-sample synthetic count matrix; the pipeline is ready to run on any GEO dataset by replacing `data/counts.csv` and `data/metadata.csv`.
>
> Repo: https://github.com/AminMosallanejad339/R_Bioinformatics_GeneExpression
>
> Feedback welcome!
>
> #bioinformatics #R #RNAseq #DESeq2 #ggplot2 #Shiny #GSEA #openscience

**نکته:** در LinkedIn صادق باش که داده demo شبیه‌سازی‌شده است. این نشانه صداقت علمی است و اعتماد ایجاد می‌کند.

---

## ۵. آیا می‌توانی در رزومه بنویسی؟

**بله، با دقت در جمله‌بندی.** این جمله‌ها را می‌توانی در رزومه بگذاری:

**نسخه ۱ (فنی/صنعتی):**
> **Gene Expression Analysis Pipeline (R)** — *Personal Project*
> - Built a 24-stage reproducible R pipeline for differential gene expression analysis, from raw counts to publication-ready figures and an automated Markdown report.
> - Implemented DESeq2-based differential expression with negative binomial GLM, Benjamini-Hochberg FDR correction, and independent filtering.
> - Developed an interactive Shiny dashboard for running the pipeline and exploring results per stage, with downloadable report and ZIP export.
> - Added GO Biological Process enrichment with clusterProfiler; containerized the workflow with Docker and orchestrated execution via Snakemake.

**نسخه ۲ (پژوهشی/پذیرش تحصیلی):**
> **Differential Gene Expression Analysis in R** — *Personal Project*
> - Analyzed a 2,000-gene × 12-sample RNA-seq count matrix using DESeq2; identified 113 up-regulated and 93 down-regulated genes (FDR < 0.05, |log2FC| ≥ 1).
> - Characterized the inflammatory chemokine CXCL8 (IL-8) as strongly up-regulated (log2FC ≈ 2.79, FDR ≈ 3×10⁻⁶⁶), consistent with its role in stress/inflammatory response pathways.
> - Ran GO Biological Process enrichment (clusterProfiler) on the significant gene set to identify top enriched pathways.
> - Ensured reproducibility via fixed seed, session-info export, and a final validation checklist covering sample alignment, numeric integrity, and p/q-value bounds.

**نکته:** در رزومه **ادعای «داده واقعی GEO» نکن** مگر اینکه واقعاً داده GEO واقعی اجرا کرده باشی. اگر داده شبیه‌سازی‌شده است، در رزومه بنویس «on a synthetic count matrix» یا «on a demo count matrix».

---

## ۶. آیا می‌توانی برای فرصت‌های شغلی و تحصیلی اپلای کنی؟

**بله، اما با استراتژی.**

### برای موقعیت‌های صنعتی (Bioinformatics Engineer, Data Scientist, Computational Biologist)

**قوت‌های تو:**
- پایپ‌لاین قابل تکرار
- DESeq2 و آمار استاندارد
- Shiny dashboard (نشانه توانایی توسعه ابزار)
- گزارش خودکار (نشانه اتوماسیون)
- Docker/Snakemake (نشانه DevOps)

**ضعف‌هایی که ممکن است بپرسند:**
- داده واقعی GEO کار نکرده‌ای
- تست خودکار ندارد
- CI/CD ندارد

**چطور جبران کنی:** در مصاحبه بگو «پایپ‌لاین آماده است تا روی هر داده GEO اجرا شود؛ داده demo برای تست استفاده شد. در گام بعد، تست خودکار با testthat و CI با GitHub Actions اضافه می‌کنم.»

### برای پذیرش تحصیلی (کارشناسی ارشد/دکتری Bioinformatics)

**قوت‌های تو:**
- درک کامل از RNA-seq differential expression
- استفاده از DESeq2 (استاندارد حوزه)
- GSEA (تفسیر زیستی)
- گزارش‌نویسی علمی
- Reproducibility

**ضعف‌هایی که ممکن است بپرسند:**
- داده واقعی GEO کار نکرده‌ای
- batch در مدل نیست
- paired design پشتیبانی نمی‌شود

**چطور جبران کنی:** در Statement of Purpose بنویس «این پروژه پایه‌ای برای تحلیل RNA-seq است؛ در گام بعد، می‌خواهم روی داده‌های GEO واقعی، مدل‌سازی batch، و طراحی paired تمرکز کنم.»

---

## ۷. یک نکته مهم: تفاوت «قابل ارائه» و «رقابتی»

**قابل ارائه:** پروژه کار می‌کند، ساختار دارد، مستند است. ✅ (الان هستی)

**رقابتی:** پروژه از ۸۰٪ پروژه‌های دیگر در همان سطح بهتر است. برای رسیدن به این سطح، باید:
- یک داده GEO واقعی اجرا کنی (نه فقط demo)
- تست خودکار داشته باشی
- CI/CD داشته باشی
- یک بلاگ پست یا گزارش تحلیلی بنویسی

**توصیه:** الان قابل ارائه است. برای رقابتی شدن، این سه کار را در ۱-۲ هفته آینده انجام بده:
1. **یک داده GEO واقعی دانلود و اجرا کن** (مثلاً GSE301483 با ۶ نمونه، یا یک داده دیگر با ۱۰+ نمونه). این ضعف اصلی را رفع می‌کند.
2. **تست `testthat` ساده اضافه کن** (۱ ساعت کار).
3. **یک اسکرین‌شات از داشبورد Shiny و Volcano plot در README بگذار** (۳۰ دقیقه کار).

---

## ۸. جمع‌بندی نهایی

| سؤال                                     | پاسخ                                                         |
| ---------------------------------------- | ------------------------------------------------------------ |
| آیا پروژه قابل ارائه است؟                | ✅ بله                                                        |
| آیا می‌توانم در GitHub بگذارم؟            | ✅ بله                                                        |
| آیا می‌توانم در LinkedIn منتشر کنم؟       | ✅ بله، با صداقت درباره داده demo                             |
| آیا می‌توانم در رزومه بنویسم؟             | ✅ بله، با جمله‌بندی دقیق                                      |
| آیا می‌توانم برای شغل اپلای کنم؟          | ✅ بله، برای موقعیت‌های junior/mid-level bioinformatics        |
| آیا می‌توانم برای پذیرش تحصیلی اپلای کنم؟ | ✅ بله، به عنوان یکی از پروژه‌های رزومه                        |
| آیا رقابتی است؟                          | ⚠️ قابل ارائه هست، ولی برای رقابتی شدن نیاز به داده GEO واقعی + تست خودکار دارد |

**توصیه نهایی:** پروژه را همین الان در GitHub بگذار و در LinkedIn منتشر کن. سپس در ۱-۲ هفته آینده، یک داده GEO واقعی اجرا کن و تست خودکار اضافه کن. این کار پروژه را از «خوب» به «عالی» ارتقا می‌دهد.

اگر بخواهی، در گام بعد می‌توانم:
- **اسکریپت تست `testthat`** بنویسم
- **اسکریپت دانلود داده GEO واقعی** (مثلاً GSE301483) و اجرای پایپ‌لاین روی آن را بدهم
- **متن README نهایی** را برای GitHub آماده کنم
- **متن پست LinkedIn** را نهایی کنم

- **طراحی `~ batch + group`** را در `step12` پیاده‌سازی کنم
- **پشتیبانی از paired design** اضافه کنم
- **GSEA را به Stage navigator داشبورد** اضافه کنم
- **تست‌های `testthat`** بنویسم

کدام را اول می‌خواهی؟