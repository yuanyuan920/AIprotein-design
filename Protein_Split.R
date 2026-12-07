
# ============================================================
# TL1A minibinder FASTA 自动拆分工具
# 功能：每100条序列拆分为一个FASTA文件
# 系统：macOS + RStudio
# ============================================================

# 1. 设置每批序列数量
BATCH_SIZE <- 100

# 2. 弹窗选择原始FASTA文件
input_file <- file.choose()

cat("选择的文件：", input_file, "\n")

# 3. 创建输出文件夹
output_dir <- file.path(
  dirname(input_file),
  "TL1A_CamSol_Batches"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# 4. 读取FASTA文件
lines <- readLines(
  input_file,
  warn = FALSE
)

lines <- trimws(lines)
lines <- lines[nzchar(lines)]

# 5. 找到所有序列标题
header_positions <- grep("^>", lines)

if (length(header_positions) == 0) {
  stop("错误：没有找到FASTA序列标题（>）")
}

if (header_positions[1] != 1) {
  stop("错误：文件开头不是FASTA标题")
}

# 6. 解析每条蛋白序列
n_sequences <- length(header_positions)

headers <- character(n_sequences)
sequences <- character(n_sequences)

for (i in seq_len(n_sequences)) {
  
  start <- header_positions[i]
  
  end <- if (i < n_sequences) {
    header_positions[i + 1] - 1
  } else {
    length(lines)
  }
  
  headers[i] <- substring(lines[start], 2)
  
  sequences[i] <- paste0(
    lines[(start + 1):end],
    collapse = ""
  )
}

# 7. 检查空序列和异常字符
if (any(!nzchar(sequences))) {
  stop("错误：发现空序列，请检查原始FASTA文件")
}

invalid <- grepl(
  "[^ACDEFGHIKLMNPQRSTVWY]",
  toupper(sequences)
)

if (any(invalid)) {
  warning(
    "发现包含非标准氨基酸字符的序列：",
    paste(which(invalid), collapse = ", ")
  )
}

# 8. 计算批次数量
n_batches <- ceiling(n_sequences / BATCH_SIZE)

cat("================================\n")
cat("总序列数量：", n_sequences, "\n")
cat("每批数量：", BATCH_SIZE, "\n")
cat("总批次数量：", n_batches, "\n")
cat("================================\n")

# 9. 建立序列映射表
mapping <- data.frame(
  Original_Index = seq_len(n_sequences),
  Sequence_ID = headers,
  Sequence = sequences,
  Batch = ceiling(
    seq_len(n_sequences) / BATCH_SIZE
  ),
  stringsAsFactors = FALSE
)

# 10. 逐批输出FASTA
for (batch in seq_len(n_batches)) {
  
  start <- (batch - 1) * BATCH_SIZE + 1
  end <- min(batch * BATCH_SIZE, n_sequences)
  
  indices <- start:end
  
  batch_file <- file.path(
    output_dir,
    sprintf(
      "TL1A_CamSol_Batch_%03d.fasta",
      batch
    )
  )
  
  output_lines <- unlist(
    lapply(indices, function(i) {
      c(
        paste0(">", headers[i]),
        sequences[i]
      )
    }),
    use.names = FALSE
  )
  
  writeLines(
    output_lines,
    batch_file
  )
  
  cat(
    "完成批次：", batch,
    " | 序列数：", length(indices),
    "\n"
  )
}

# 11. 导出序列映射表
write.csv(
  mapping,
  file.path(
    output_dir,
    "TL1A_Sequence_Mapping.csv"
  ),
  row.names = FALSE
)

# 12. 导出批次统计表
batch_summary <- data.frame(
  Batch = seq_len(n_batches),
  Sequence_Count = as.integer(
    table(mapping$Batch)
  )
)

write.csv(
  batch_summary,
  file.path(
    output_dir,
    "TL1A_Batch_Summary.csv"
  ),
  row.names = FALSE
)

# 13. 最终检查
output_files <- list.files(
  output_dir,
  pattern = "^TL1A_CamSol_Batch_[0-9]+\\.fasta$",
  full.names = TRUE
)

count_fasta <- function(file) {
  sum(grepl("^>", readLines(file, warn = FALSE)))
}

counts <- vapply(
  output_files,
  count_fasta,
  integer(1)
)

stopifnot(
  length(output_files) == n_batches,
  sum(counts) == n_sequences,
  all(counts <= BATCH_SIZE)
)

cat("\n全部拆分完成！\n")
cat("输出目录：", output_dir, "\n")
cat("总序列数量核对：", sum(counts), "\n")

# 14. 在Mac上打开输出文件夹
if (Sys.info()[["sysname"]] == "Darwin") {
  system2("open", output_dir)
}

