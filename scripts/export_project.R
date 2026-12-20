
# ==========================================
# Export project snapshot for code review
# ==========================================

# 1. Select project directory
project_dir <- choose.dir(
  caption = "Select your RNA-seq project folder"
)

if (is.na(project_dir) || project_dir == "") {
  stop("No project folder selected.")
}

# 2. Output file on Desktop
desktop <- file.path(Sys.getenv("USERPROFILE"), "Desktop")

if (!dir.exists(desktop)) {
  desktop <- path.expand("~/Desktop")
}

output_file <- file.path(desktop, "project_snapshot.txt")

# 3. Files to include
allowed_extensions <- c(
  "R", "r", "Rmd", "md", "yml", "yaml",
  "txt", "json", "toml", "sh", "py"
)

important_files <- c(
  "Dockerfile", "Snakefile", "Makefile",
  "DESCRIPTION", "renv.lock", ".gitignore"
)

# Excluded directories
excluded_dirs <- c(
  ".git", "renv", "packrat", "library",
  "outputs", "temp", "tmp", ".Rproj.user"
)

# 4. Collect files
all_files <- list.files(
  project_dir,
  recursive = TRUE,
  full.names = TRUE,
  all.files = TRUE,
  include.dirs = FALSE
)

relative_paths <- substring(
  all_files,
  nchar(normalizePath(project_dir, winslash = "/")) + 2
)

keep <- vapply(seq_along(all_files), function(i) {
  path_parts <- strsplit(
    gsub("\\\\", "/", relative_paths[i]),
    "/"
  )[[1]]

  if (any(path_parts %in% excluded_dirs)) return(FALSE)

  ext <- tools::file_ext(all_files[i])
  filename <- basename(all_files[i])

  filename %in% important_files ||
    tolower(ext) %in% tolower(allowed_extensions)
}, logical(1))

selected_files <- all_files[keep]
selected_paths <- relative_paths[keep]

# 5. Write report
con <- file(output_file, open = "wt", encoding = "UTF-8")

writeLines("RNA-SEQ PROJECT SNAPSHOT", con)
writeLines("========================", con)
writeLines(paste("Project:", basename(project_dir)), con)
writeLines(paste("Generated:", Sys.time()), con)

writeLines("\nPROJECT FILE TREE\n", con)
writeLines(selected_paths, con)

writeLines("\n\nFILE CONTENTS\n", con)

for (i in seq_along(selected_files)) {

  file_path <- selected_files[i]
  relative_path <- selected_paths[i]

  writeLines(
    paste0(
      "\n\n========================================\n",
      "FILE: ", relative_path, "\n",
      "========================================\n"
    ),
    con
  )

  # Skip large files
  file_size <- file.info(file_path)$size

  if (is.na(file_size) || file_size > 500000) {
    writeLines("[SKIPPED: File larger than 500 KB]", con)
    next
  }

  # Read text files only
  content <- tryCatch(
    readLines(file_path, warn = FALSE, encoding = "UTF-8"),
    error = function(e) NULL
  )

  if (is.null(content)) {
    writeLines("[Could not read as text]", con)
  } else {
    writeLines(content, con)
  }
}

close(con)

message("Snapshot created: ", output_file)
