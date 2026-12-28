suppressMessages(require(DescTools))    
suppressMessages(require(data.table))
suppressMessages(require(dplyr))
suppressMessages(require(argparser))
`%notin%` <- Negate(`%in%`)

#parse arguments:
parser <- arg_parser('Calculates melting scores for supplied genomic intervals by comparing insulation scores of one cell type versus another. Input and reference files need to be in c(\"chrom\", \"viewpoint\", \"IS_distance\" , \"IS\") format', hide.opts = TRUE)

parser <- add_argument(parser, "--cores", type="integer", default=NULL,
                       help="Indicate how many cores should be used for computation. If not set, data.table reads environment variables and uses all ligcal CPUs available")
parser <- add_argument(parser, "--referenceIS", short='-r',
                       help="Indicate path to file that contains insulation scores of reference (usually ESC)")
parser <- add_argument(parser, "--inputIS", short='-i', 
                       help="Indicate path to file that contains insulation scores of input")
parser <- add_argument(parser, "--genomicIntervals", short='-g', 
                       help="Indicate path to file that contains genomic intervals in c(\"chrom\", \"start\", \"end\", \"ID\") format")
parser <- add_argument(parser, "--outfile",  default=paste0(getwd(), '/melting_scores.tsv'),
                       help="Indicate path and filename to which output table should be saved")
parser <- add_argument(parser, "--comparison",  default='decondensation',
                       help="direction of comparison: please indicate 'decondensation' for detection of melting events or 'condensation' for chromatin compaction" )
parser <- add_argument(parser, "--cutoff_NA", short='-c', default=0.5,
                       help="Indicate percentage (value between 0 and 0.99) of acceptable missing insulation score values. By default, melting scores of genomic intervals that contain more than 50% of missing values will not be computed")
parser <- add_argument(parser, "--n-tests", type="numeric",
                       help="Required. Number of tests for the Bonferroni term of the score. It is fixed by the caller, so that scores do not depend on how many intervals are supplied")

#-log10 of the asymptotic one-sided two-sample KS p-value, exp(-2mn/(m+n) D^2).
#Computed on the log scale, so that it stays finite where the p-value itself underflows to 0.
one_sided_ks_neglog10_p <- function(x, y, direction) {
  x <- as.numeric(x[!is.na(x)])
  y <- as.numeric(y[!is.na(y)])
  m <- length(x)
  n <- length(y)
  if(m == 0 | n == 0){
    return(NA_real_)
  }
  values <- c(x, y)
  value_order <- order(values)
  #difference of the two empirical distribution functions (ref - inp) after each distinct value
  ecdf_difference <- cumsum(ifelse(value_order <= m, 1 / m, -1 / n))
  ecdf_difference <- ecdf_difference[c(which(diff(values[value_order]) != 0), m + n)]
  D <- max(0, if(direction == 'greater') ecdf_difference else -ecdf_difference)
  2 * m * n / (m + n) * D^2 / log(10)
}

main <- function() {
  args <- parse_args(parser)
  
  #catch error: no matrix supplied
  if(is.na(args$referenceIS[1]) |
     is.na(args$inputIS[1]) ){
    stop('No input or reference insulation score supplied. Please use the -i and -r flags and specify paths to these files or run \"Rscript Meltron.R --help\" to get help')
  }
  
  #catch error: no matrix supplied
  if(args$cutoff_NA >= 1 | 
     args$cutoff_NA < 0 ){
    stop('NA cutoff out of bounds. Needs to be between 0 (no melting scores removed) to 0.99 (at least 99% of insulation scores over genomic intervals are NA)')
  }
  
  #set number of threads to be used by data.table:
  if(!is.na(args$cores)) setDTthreads(threads = args$cores)
  message('[Meltron] data.table threads: ', getDTthreads())
  
  #catch error: number of tests not supplied
  if(is.na(args$n_tests)){
    stop('--n-tests is required')
  }

  #catch error if no writing permission in outfile directory
  if(file.create(args$outfile) == FALSE){
    stop('No writing permission in the --outfile directory')
  }
  
  #catch error if args$comparison doesn' match naming requirements:
  if(args$comparison %notin% c('decondensation','condensation')){
    stop("--comparison parametermust be set to either 'condensation' or 'decondensation'")
  }
  #direction of comparison: set side of comparison for KS test and set the name of the column of the outfile:
  comparison_direction <- case_when(args$comparison == 'decondensation' ~ 'less',
                                    args$comparison == 'condensation' ~ 'greater')
  
  #name variable according to direction of comparison
  score_variable_name <- case_when(comparison_direction == 'less' ~ quote('melting_score'),
                                   comparison_direction == 'greater' ~ quote('compaction_score'))
  
  #read in genomic intervals; numeric coordinates are exact far beyond the 32-bit integer range
  genomic_intervals <- fread(args$genomicIntervals, integer64 = 'numeric')
  setnames(genomic_intervals, c('chrom', 'start', 'end', 'ID'))
  
  #nothing to test: write a table without rows
  if(nrow(genomic_intervals) == 0 | args$n_tests <= 0){
    message('[Meltron] no intervals or no tests; writing a header-only table')
    writeLines(paste(c('chrom', 'start', 'end', 'ID', as.character(score_variable_name),
                       'perc_na_or_missing_ref', 'perc_na_or_missing_inp'), collapse = '\t'), args$outfile)
    return(invisible(NULL))
  }
  
  genomic_intervals[, ':='(chrom = as.character(chrom), start = as.numeric(start), end = as.numeric(end))]
  if(anyNA(genomic_intervals$start) | anyNA(genomic_intervals$end) |
     any(genomic_intervals$start < 0 | genomic_intervals$end <= genomic_intervals$start, na.rm = TRUE)){
    stop('genomic intervals must satisfy 0 <= start < end')
  }
  
  #read in insulation scores:
  reference_IS <- fread(args$referenceIS, integer64 = 'numeric')
  input_IS <- fread(args$inputIS, integer64 = 'numeric')
  
  
  #catch error if matrix has wrong format
  if(dim(input_IS)[2] != 4 | 
     dim(reference_IS)[2] != 4){
    stop('matrix does not have 4 columns. input a matrix in c(\"chrom\", \"viewpoint\", \"IS_distance\" , \"IS\") format')
  }
  
  #set uniform column names
  setnames(reference_IS, c('chrom', 'viewpoint_start', 'IS_distance', 'IS_ref'))
  setnames(input_IS, c('chrom', 'viewpoint_start', 'IS_distance', 'IS_inp'))
  reference_IS[, chrom := as.character(chrom)]
  input_IS[, chrom := as.character(chrom)]
  
  #merge IS tables of reference and input
  IS_table <- merge(input_IS, reference_IS, all=TRUE)
  rm(reference_IS, input_IS)
  
  
  #Determine the matrix resolution and IS length scales
  matrix_resolution <- DescTools::GCD(unique(IS_table$viewpoint_start))
  IS_sizes <- unique(IS_table$IS_distance)
  n_IS_sizes <- length(IS_sizes)
  
  #catch error: matrix resolution is lower than 1000 bp 
  if(matrix_resolution < 1000){
    stop('Matrix resolution is below 1000 bp as determined by greatest common divisor of inputIS$viewpoint and referenceIS$viewpoint. Please make sure that the start viewpoint is expressed in multiples of your matrix resolution')
  }
  
  #extend genomic interval coordinates to match matrix_resolution; intervals are half-open [start, end)
  genomic_intervals[, 'start_bin' := floor(start / matrix_resolution) * matrix_resolution ]
  genomic_intervals[, 'end_bin' := ceiling(end / matrix_resolution) * matrix_resolution ]
  
  #score every interval; rows are found through the key instead of a scan of the whole table
  setkey(IS_table, chrom, viewpoint_start)
  score_interval <- function(row){
    element_row <- genomic_intervals[row]
    interval_bins <- seq(element_row$start_bin, element_row$end_bin - matrix_resolution, by = matrix_resolution)
    IS_table_subset <- IS_table[.(element_row$chrom, interval_bins), .(IS_ref, IS_inp), nomatch = NULL]
    n_expected_values <- length(interval_bins) * n_IS_sizes
    #when NA in both ref and inp, these entries would be missing from the table
    missing <- n_expected_values - dim(IS_table_subset)[1] 
    na_ref <- sum(is.na(IS_table_subset$IS_ref))
    na_inp <- sum(is.na(IS_table_subset$IS_inp))
    perc_na_or_missing_ref <- (missing + na_ref) / n_expected_values
    perc_na_or_missing_inp <- (missing + na_inp) / n_expected_values
    
    #only run KS test if not more than x percent NAs in the genomic interval, otherwise the score is NA
    ks_neglog10_p <- NA_real_
    if( args$cutoff_NA  >=  perc_na_or_missing_ref &
        args$cutoff_NA  >=  perc_na_or_missing_inp){
      ks_neglog10_p <- one_sided_ks_neglog10_p(IS_table_subset$IS_ref,
                                               IS_table_subset$IS_inp,
                                               comparison_direction)
    }
    list(chrom = element_row$chrom,
         start = element_row$start_bin,
         end = element_row$end_bin,
         ID = element_row$ID,
         ks_neglog10_p = ks_neglog10_p,
         perc_na_or_missing_ref = sprintf(perc_na_or_missing_ref, fmt='%#.2f'),
         perc_na_or_missing_inp = sprintf(perc_na_or_missing_inp, fmt='%#.2f'))
  }
  loop_out <- rbindlist(lapply(seq_len(nrow(genomic_intervals)), score_interval))
  
  #calculate melting score: Bonferroni correction for the fixed number of tests, on the log scale
  loop_out[, score:= sprintf(pmax(0, ks_neglog10_p - log10(args$n_tests)), fmt='%#.2f')]
  file_out <- loop_out[, .(chrom, start, end, ID, score, perc_na_or_missing_ref, perc_na_or_missing_inp)]
  setnames(file_out, old = 'score', new=eval(score_variable_name))
  
  fwrite(file_out, args$outfile, sep='\t', na='NA', quote=FALSE, scipen=999)
}

main()
