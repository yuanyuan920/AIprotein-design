# Universal CamSol Screening | R >= 4.1 | macOS / Windows / Linux
# Input: one or more CamSol TSV files, optional matching FASTA files.
# IMPORTANT: CamSol Name can be truncated and IDs reused. Never join by short ID alone.
# Matching strategy: exact full header; otherwise strictly verified row-order match within paired batches.
# Row-order matching is an assumption, not sequence identity proof. Inspect match_status.

options(stringsAsFactors = FALSE)
if (!requireNamespace('ggplot2', quietly = TRUE)) {
  message('Optional: install.packages("ggplot2") to produce plots')
}

# ---- SETTINGS: edit these for a new target ----
TARGET <- ' TNFR1'                   # e.g. 'TNFR1'之后的靶点就修改这个位置。
TOP_FRACTION <- 0.20              # top 20% by protein variant score
LOW_PROFILE_CUTOFF <- 0          # exploratory threshold; NOT a CamSol pass/fail cutoff
ALLOW_VERIFIED_ROW_ORDER <- TRUE # only if TSV and FASTA were generated in the same order
# Batch pairing uses a common batch token (batch_01 etc.). If absent, use one TSV and one FASTA.

choose_directory <- function(prompt) {
  if (interactive() && capabilities('tcltk')) {
    p <- tryCatch(tcltk::tk_choose.dir(caption=prompt), error=function(e) NA_character_)
    if (length(p)==1 && !is.na(p) && nzchar(p)) return(p)
  }
  p <- readline(paste0(prompt, ' (paste directory path): '))
  if (!dir.exists(p)) stop('Directory not found: ', p)
  normalizePath(p)
}

# Put TSV and FASTA files together in one folder; other files are ignored.
INPUT_DIR <- choose_directory('Select folder containing CamSol TSV and FASTA files')
OUTPUT_DIR <- file.path(INPUT_DIR, paste0(TARGET, '_CamSol_Analysis'))
dir.create(OUTPUT_DIR, recursive=TRUE, showWarnings=FALSE)

batch_token <- function(path) {
  x <- tolower(basename(path))
  m <- regexpr('batch[_ -]?[0-9]+', x, perl=TRUE)
  if (m[1] == -1) return(NA_character_)
  gsub('[^0-9]', '', regmatches(x,m)) |> as.integer() |> sprintf(fmt='%03d')
}

read_fasta <- function(path) {
  z <- readLines(path, warn=FALSE)
  z <- sub('\\r$', '', z)
  starts <- which(startsWith(z, '>'))
  if (!length(starts)) stop('No FASTA records: ', path)
  ends <- c(starts[-1]-1L, length(z))
  headers <- substring(z[starts], 2)
  seqs <- mapply(function(a,b) paste0(trimws(z[seq.int(a+1,b)]), collapse=''), starts, ends, USE.NAMES=FALSE)
  seqs <- toupper(gsub('\\s+', '', seqs))
  data.frame(header=headers, sequence=seqs, seq_length=nchar(seqs),
             fasta_file=basename(path), fasta_row=seq_along(seqs))
}

parse_profile <- function(s) {
  if (is.na(s) || !nzchar(trimws(s))) return(numeric())
  parts <- trimws(strsplit(s, ';', fixed=TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  suppressWarnings(as.numeric(parts))
}

longest_true <- function(x) {
  if (!length(x) || !any(x, na.rm=TRUE)) return(0L)
  rr <- rle(replace(x, is.na(x), FALSE))
  max(rr$lengths[rr$values])
}

profile_stats <- function(s) {
  v <- parse_profile(s)
  if (!length(v) || any(!is.finite(v))) {
    return(c(profile_length=length(v), profile_mean=NA_real_, profile_min=NA_real_,
             fraction_below_cutoff=NA_real_, longest_low_run=NA_real_,
             low_run_start=NA_real_, low_run_end=NA_real_))
  }
  low <- v < LOW_PROFILE_CUTOFF
  rr <- rle(low)
  idx <- which(rr$values)
  if (length(idx)) {
    j <- idx[which.max(rr$lengths[idx])]
    en <- cumsum(rr$lengths)[j]; st <- en-rr$lengths[j]+1L
  } else { st <- NA_integer_; en <- NA_integer_ }
  c(profile_length=length(v), profile_mean=mean(v), profile_min=min(v),
    fraction_below_cutoff=mean(low), longest_low_run=longest_true(low),
    low_run_start=st, low_run_end=en)
}

read_camsol <- function(path) {
  x <- read.delim(path, sep='\t', check.names=FALSE, quote='',
                  comment.char='', fileEncoding='UTF-8', stringsAsFactors=FALSE)
  names(x) <- trimws(sub('^\\ufeff','',names(x)))
  needed <- c('Name','pH','protein variant score','intrinsic solubility profile')
  if (!all(needed %in% names(x))) stop('Missing columns in ', basename(path), ': ',
                                      paste(setdiff(needed,names(x)), collapse=', '))
  data.frame(camsol_name=as.character(x[['Name']]),
             pH=suppressWarnings(as.numeric(x[['pH']])),
             camsol_score=suppressWarnings(as.numeric(x[['protein variant score']])),
             profile=as.character(x[['intrinsic solubility profile']]),
             tsv_file=basename(path), tsv_row=seq_len(nrow(x)))
}

all_tsv <- sort(list.files(INPUT_DIR, pattern='\\.tsv$', full.names=TRUE, ignore.case=TRUE))
all_fasta <- sort(list.files(INPUT_DIR, pattern='\\.(fasta|fa|faa)$', full.names=TRUE, ignore.case=TRUE))
if (!length(all_tsv)) stop('No TSV files in input folder')

pair_fasta <- function(tsv) {
  if (!length(all_fasta)) return(NA_character_)
  if (length(all_tsv)==1 && length(all_fasta)==1) return(all_fasta[1])
  token <- batch_token(tsv)
  candidates <- all_fasta[vapply(all_fasta, function(f) identical(batch_token(f),token) && !is.na(token), logical(1))]
  if (length(candidates)==1) return(candidates)
  NA_character_
}

process_batch <- function(path) {
  x <- read_camsol(path)
  fp <- pair_fasta(path)
  x$header <- NA_character_; x$sequence <- NA_character_; x$seq_length <- NA_integer_
  x$fasta_file <- NA_character_; x$match_status <- 'NO_FASTA_OR_AMBIGUOUS_PAIR'
  if (!is.na(fp)) {
    f <- read_fasta(fp)
    # Full exact header is safe only when unique on both sides.
    if (!anyDuplicated(f$header) && !anyDuplicated(x$camsol_name) &&
        all(x$camsol_name %in% f$header)) {
      ix <- match(x$camsol_name, f$header)
      x$header <- f$header[ix]; x$sequence <- f$sequence[ix]
      x$seq_length <- f$seq_length[ix]; x$fasta_file <- basename(fp)
      x$match_status <- 'EXACT_HEADER'
    } else if (ALLOW_VERIFIED_ROW_ORDER && nrow(x)==nrow(f)) {
      # Three checks: order, name-prefix compatibility, profile length.
      # Still not a sequence-identity proof: requires user to confirm input provenance.
      prefix_ok <- vapply(seq_len(nrow(x)), function(i) {
        a <- x$camsol_name[i]; b <- f$header[i]
        nzchar(a) && (startsWith(b,a) || startsWith(a,b) ||
          identical(strsplit(a,'|',fixed=TRUE)[[1]][1], strsplit(b,'|',fixed=TRUE)[[1]][1]))
      }, logical(1))
      prof_len <- vapply(x$profile, function(z) length(parse_profile(z)), integer(1))
      length_ok <- prof_len == f$seq_length
      if (all(prefix_ok & length_ok)) {
        x$header <- f$header; x$sequence <- f$sequence
        x$seq_length <- f$seq_length; x$fasta_file <- basename(fp)
        x$match_status <- 'ROW_ORDER_VERIFIED_ASSUMPTION'
      } else {
        x$match_status <- ifelse(prefix_ok & length_ok,
                                 'UNMATCHED_BATCH_CHECK_FAILED', 'UNMATCHED_BATCH_CHECK_FAILED')
        warning('Cannot safely pair batch ',basename(path),': check FASTA order/length/name')
      }
    } else {
      warning('No unique matching route for ',basename(path))
    }
  }
  x
}

batches <- lapply(all_tsv, process_batch)
dat <- do.call(rbind,batches)
row.names(dat) <- NULL
metrics <- t(vapply(dat$profile, profile_stats, numeric(7)))
dat <- cbind(dat,as.data.frame(metrics))
dat$profile_length_matches_fasta <- ifelse(is.na(dat$seq_length),NA,
                                           dat$profile_length == dat$seq_length)
dat$valid_score <- is.finite(dat$camsol_score)
dat$valid_profile <- is.finite(dat$profile_mean) & dat$profile_length>0
# Different pH settings must not be compared directly. Rank within pH groups.
dat$rank_within_pH <- NA_integer_; dat$rank_percent_within_pH <- NA_real_
dat$priority <- 'QC_REVIEW'
for (ph in unique(dat$pH[is.finite(dat$pH)])) {
  ii <- which(dat$pH==ph & dat$valid_score & dat$valid_profile &
              (is.na(dat$profile_length_matches_fasta) | dat$profile_length_matches_fasta))
  if (!length(ii)) next
  ii <- ii[order(-dat$camsol_score[ii], dat$tsv_file[ii], dat$tsv_row[ii])]
  dat$rank_within_pH[ii] <- seq_along(ii)
  dat$rank_percent_within_pH[ii] <- seq_along(ii)/length(ii)
  dat$priority[ii] <- ifelse(dat$rank_percent_within_pH[ii]<=TOP_FRACTION,
                             'HIGH',ifelse(dat$rank_percent_within_pH[ii]<=0.5,'MEDIUM','LOW'))
}
# Distinct candidates may share the same short ID. Preserve all rows and unique record keys.
dat$record_key <- sprintf('%s__row%04d', sub('\\.tsv$','',dat$tsv_file,ignore.case=TRUE),dat$tsv_row)
dat$short_id <- sub('\\|.*$','',dat$camsol_name)
dat <- dat[order(dat$pH,-dat$camsol_score,na.last=TRUE),]

write.csv(dat,file.path(OUTPUT_DIR,'01_all_candidates_ranked.csv'),row.names=FALSE,na='')
write.csv(dat[dat$priority=='HIGH',],file.path(OUTPUT_DIR,'02_top_candidates.csv'),row.names=FALSE,na='')
write.csv(dat[!dat$valid_score | !dat$valid_profile |
                (!is.na(dat$profile_length_matches_fasta) & !dat$profile_length_matches_fasta) |
                grepl('UNMATCHED|NO_FASTA',dat$match_status),],
          file.path(OUTPUT_DIR,'03_QC_review.csv'),row.names=FALSE,na='')
write.csv(dat[,c('record_key','short_id','camsol_name','tsv_file','tsv_row','fasta_file',
                 'match_status','profile_length','seq_length','profile_length_matches_fasta')],
          file.path(OUTPUT_DIR,'04_sequence_mapping_audit.csv'),row.names=FALSE,na='')

# Export FASTA only when mapping is supported. Keep unique IDs, not duplicated short IDs.
export_fasta <- function(d,path) {
  d <- d[!is.na(d$sequence) & nzchar(d$sequence) &
         d$match_status %in% c('EXACT_HEADER','ROW_ORDER_VERIFIED_ASSUMPTION'),]
  if (!nrow(d)) return(invisible(NULL))
  lines <- unlist(lapply(seq_len(nrow(d)),function(i) {
    c(paste0('>',d$record_key[i],' score=',d$camsol_score[i],
             ' original_short_id=',d$short_id[i]), d$sequence[i])
  }),use.names=FALSE)
  writeLines(lines,path)
}
export_fasta(dat[dat$priority=='HIGH',],file.path(OUTPUT_DIR,'05_top_candidates.fasta'))

if (requireNamespace('ggplot2',quietly=TRUE)) {
  library(ggplot2)
  plot_data <- dat[dat$valid_score & is.finite(dat$pH),]
  if (nrow(plot_data)) {
    p1 <- ggplot(plot_data,aes(x=camsol_score))+geom_histogram(bins=35,fill='#74A9CF',color='white')+
      facet_wrap(~pH,scales='free_y')+theme_bw(base_size=12)+
      labs(title=paste(TARGET,'CamSol score distribution'),x='Protein variant score',y='Count')
    ggsave(file.path(OUTPUT_DIR,'06_score_distribution.png'),p1,width=8,height=5,dpi=300)
    p2 <- ggplot(plot_data,aes(x=camsol_score,y=longest_low_run,color=priority))+
      geom_point(alpha=.7)+theme_bw(base_size=12)+
      labs(title='Solubility vs longest low-profile region',x='Protein variant score',
           y=paste0('Longest consecutive profile < ',LOW_PROFILE_CUTOFF))
    ggsave(file.path(OUTPUT_DIR,'07_score_vs_local_risk.png'),p2,width=8,height=5,dpi=300)
  }
  top <- dat[dat$priority=='HIGH' & dat$valid_profile,]
  top <- head(top[order(-top$camsol_score),],30)
  if (nrow(top)) {
    prof <- do.call(rbind,lapply(seq_len(nrow(top)),function(i) {
      v <- parse_profile(top$profile[i]);data.frame(record_key=top$record_key[i],position=seq_along(v),value=v)
    }))
    p3 <- ggplot(prof,aes(position,value,group=record_key))+
      geom_line(linewidth=.35,color='#3B83A5')+geom_hline(yintercept=LOW_PROFILE_CUTOFF,linetype='dashed')+
      facet_wrap(~record_key,scales='free_x')+theme_bw(base_size=9)+
      labs(title='Top candidates: intrinsic solubility profiles',x='Residue position',y='Intrinsic profile')
    ggsave(file.path(OUTPUT_DIR,'08_top_profiles.png'),p3,width=13,height=10,dpi=220)
  }
}

writeLines(c(
  paste('Target:',TARGET),paste('TSV files:',length(all_tsv)),
  paste('FASTA files:',length(all_fasta)),paste('Records:',nrow(dat)),
  paste('Unique short IDs:',length(unique(dat$short_id))),
  paste('Valid scores:',sum(dat$valid_score)),
  paste('Top records:',sum(dat$priority=='HIGH')),
  paste('Match statuses:',paste(names(table(dat$match_status)),as.integer(table(dat$match_status)),collapse='; ')),
  'WARNING: ROW_ORDER_VERIFIED_ASSUMPTION depends on FASTA and TSV having identical record order.',
  'WARNING: Local negative profiles are exploratory, not validated aggregation thresholds.',
  'WARNING: CamSol is not a binding affinity, expression, or functional activity prediction.'
),file.path(OUTPUT_DIR,'00_README_QC.txt'))
cat('\nDONE. Results in: ',OUTPUT_DIR,'\n',sep='')
