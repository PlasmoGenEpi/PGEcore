#' Read SNP call data for THEREALMcCOIL
#'
#' Validates the required columns and keeps only biallelic loci with an
#' observed reference base (see [filter_biallelic()]).
#'
#' @param snp_calls Path to an independent, collapsed SNP call TSV.
#' @return A data frame with `specimen_name`, `snp_name`, `ref_base`,
#'   `seq_base`, `reads`.
#' @keywords internal
read_and_preprocess_snp_call <- function(snp_calls) {
  required_cols <- c("specimen_name", "snp_name", "reads", "ref_base", "seq_base")
  df_snp_call <- readr::read_tsv(
    snp_calls,
    col_types = readr::cols(specimen_name = readr::col_character())
  )
  validate_required_columns(df_snp_call, required_cols, "SNP data")
  df_snp_call |>
    dplyr::select(dplyr::all_of(required_cols)) |>
    filter_biallelic()
}

#' Reference and alternate allele of each biallelic SNP
#'
#' Both McCOIL models estimate the frequency of the non-reference allele.
#'
#' @param df Output of `read_and_preprocess_snp_call()`.
#' @return A tibble with `snp_name`, `ref_base` and `alt_base`.
#' @keywords internal
mccoil_alt_alleles <- function(df) {
  df |>
    dplyr::filter(.data$seq_base != .data$ref_base) |>
    dplyr::distinct(.data$snp_name, .data$ref_base, alt_base = .data$seq_base) |>
    dplyr::arrange(.data$snp_name)
}

#' Format SNP calls for the McCOIL categorical model
#'
#' @param df Output of `read_and_preprocess_snp_call()`.
#' @return A data frame (samples x sites) of scores `1` / `0` / `0.5` / `-1`,
#'   where `1` is homozygous non-reference and `0` homozygous reference.
#' @keywords internal
prep_input_categorical <- function(df) {
  df_recode <- df |>
    dplyr::mutate(allele_idx = dplyr::if_else(.data$seq_base == .data$ref_base, 0, 1)) |>
    dplyr::select("specimen_name", "snp_name", "allele_idx") |>
    dplyr::group_by(.data$specimen_name, .data$snp_name) |>
    dplyr::summarise(
      count = dplyr::n(),
      score = dplyr::case_when(
        .data$count == 0 ~ -1,
        all(.data$allele_idx == 0) ~ 0,
        all(.data$allele_idx == 1) ~ 1,
        TRUE ~ 0.5
      ),
      .groups = "drop"
    )

  df_wide <- df_recode |>
    dplyr::select(-"count") |>
    tidyr::pivot_wider(names_from = "snp_name", values_from = "score")

  df_wide[is.na(df_wide)] <- -1

  df_mat <- data.frame(df_wide[, -1])
  colnames(df_mat) <- colnames(df_wide)[-1]
  rownames(df_mat) <- dplyr::pull(df_wide, "specimen_name")
  df_mat
}

#' Restrict SNP calls to biallelic loci with an observed reference base
#'
#' Both McCOIL models represent a locus as a reference and one alternate
#' allele. Loci are kept when exactly two distinct `seq_base` values are
#' observed and one of them is `ref_base`; monomorphic and multiallelic loci,
#' and loci whose reference base is never observed, are dropped with a warning.
#'
#' @param df SNP calls with `snp_name`, `ref_base`, `seq_base` and `reads`.
#' @return `df` filtered to those loci.
#' @keywords internal
filter_biallelic <- function(df) {
  refs <- dplyr::distinct(df, .data$snp_name, .data$ref_base)
  multi_ref <- unique(refs$snp_name[duplicated(refs$snp_name)])
  if (length(multi_ref) > 0) {
    stop(
      "ref_base differs between rows of the same SNP: ",
      paste(multi_ref, collapse = ", "),
      call. = FALSE
    )
  }

  loci <- df |>
    dplyr::distinct(.data$snp_name, .data$ref_base, .data$seq_base) |>
    dplyr::group_by(.data$snp_name) |>
    dplyr::summarise(
      n_alleles = dplyr::n(),
      has_ref = any(.data$seq_base == .data$ref_base),
      .groups = "drop"
    )

  n_mono <- sum(loci$n_alleles < 2)
  n_multi <- sum(loci$n_alleles > 2)
  n_no_ref <- sum(loci$n_alleles == 2 & !loci$has_ref)
  if (n_mono > 0 || n_multi > 0) {
    warning(
      "Dropping non-biallelic loci: ", n_mono, " monomorphic, ", n_multi,
      " multiallelic. McCOIL supports only biallelic loci.",
      call. = FALSE
    )
  }
  if (n_no_ref > 0) {
    warning(
      "Dropping ", n_no_ref, " biallelic loci whose reference base was never ",
      "observed: ",
      paste(loci$snp_name[loci$n_alleles == 2 & !loci$has_ref], collapse = ", "),
      call. = FALSE
    )
  }

  keep <- loci$snp_name[loci$n_alleles == 2 & loci$has_ref]
  if (length(keep) == 0) {
    stop(
      "No biallelic loci with an observed reference base remain; McCOIL ",
      "cannot be run on this input.",
      call. = FALSE
    )
  }

  dplyr::filter(df, .data$snp_name %in% keep)
}

#' Format SNP calls for the McCOIL proportional model
#'
#' @param df Output of `read_and_preprocess_snp_call()`.
#' @return A list with `a1` (non-reference allele) and `a2` (reference allele)
#'   read-count matrices.
#' @keywords internal
prep_input_prop <- function(df) {
  df_with_allele_idx <- df |>
    dplyr::mutate(
      allele_idx = dplyr::if_else(.data$seq_base == .data$ref_base, 2L, 1L)
    )

  df_allele1 <- df_with_allele_idx |>
    dplyr::filter(.data$allele_idx == 1) |>
    dplyr::select("specimen_name", "snp_name", "reads") |>
    tidyr::pivot_wider(values_from = "reads", names_from = "snp_name") |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ tidyr::replace_na(., 0)))

  column_names <- colnames(df_allele1)
  df_allele1 <- data.frame(df_allele1)
  colnames(df_allele1) <- column_names
  row.names(df_allele1) <- df_allele1$specimen_name
  df_allele1 <- df_allele1[, -1, drop = FALSE]

  df_allele2 <- df_with_allele_idx |>
    dplyr::filter(.data$allele_idx == 2) |>
    dplyr::select("specimen_name", "snp_name", "reads") |>
    tidyr::pivot_wider(values_from = "reads", names_from = "snp_name") |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ tidyr::replace_na(., 0)))

  column_names <- colnames(df_allele2)
  df_allele2 <- data.frame(df_allele2)
  colnames(df_allele2) <- column_names
  row.names(df_allele2) <- df_allele2$specimen_name
  df_allele2 <- df_allele2[, -1, drop = FALSE]

  # Each pivot orders columns by first appearance and keeps only specimens with a
  # read for that allele. McCOIL_prop reads both matrices as flat vectors of the
  # same shape, so place both on the full specimen x locus grid, with a missing
  # combination counted as zero reads.
  specimens <- unique(df_with_allele_idx$specimen_name)
  loci <- unique(df_with_allele_idx$snp_name)
  on_grid <- function(d) {
    out <- matrix(0, nrow = length(specimens), ncol = length(loci),
                  dimnames = list(specimens, loci))
    r <- intersect(specimens, rownames(d))
    cl <- intersect(loci, colnames(d))
    if (length(r) > 0 && length(cl) > 0) {
      out[r, cl] <- as.matrix(d[r, cl, drop = FALSE])
    }
    as.data.frame(out)
  }

  a1 <- on_grid(df_allele1)
  a2 <- on_grid(df_allele2)

  # McCOIL_prop treats a negative count as a missing locus; mark specimen-locus
  # pairs with no reads for either allele that way.
  uncovered <- (a1 + a2) == 0
  a1[uncovered] <- -1
  a2[uncovered] <- -1

  list(a1 = a1, a2 = a2)
}

#' Starting COI for each McCOIL chain
#'
#' @param M0 One starting COI for every chain, or one per chain, as a numeric
#'   vector or a comma-separated string such as `"1,5,15"`.
#' @param n_chains Number of chains.
#' @param maxCOI Upper bound for COI.
#' @return Integer vector with one starting COI per chain.
#' @keywords internal
mccoil_chain_starts <- function(M0, n_chains, maxCOI) {
  starts <- if (is.character(M0)) {
    suppressWarnings(as.numeric(trimws(unlist(strsplit(M0, ",", fixed = TRUE)))))
  } else {
    as.numeric(M0)
  }
  if (length(starts) == 0 || anyNA(starts) || any(starts != round(starts)) ||
      any(starts < 1) || any(starts > maxCOI)) {
    stop("--M0 must be whole numbers from 1 to maxCOI (", maxCOI, ")", call. = FALSE)
  }
  if (length(starts) == 1) {
    starts <- rep(starts, n_chains)
  }
  if (length(starts) != n_chains) {
    stop(
      "--M0 gives ", length(starts), " starting COIs but n_chains is ", n_chains,
      "; give one value for all chains or one per chain",
      call. = FALSE
    )
  }
  as.integer(starts)
}

#' Run a single McCOIL chain and return its per-iteration trace
#'
#' Runs one MCMC chain of the requested model with a given seed, writing its
#' trace and summary to `output` under `work_dir`, and reads the trace back.
#'
#' @param mccoil_input Prepared model input: the genotype matrix for the
#'   categorical model, or a list with `a1`/`a2` matrices for the proportional
#'   model.
#' @param model `"categorical"` or `"proportional"`.
#' @param M0 Starting COI for this chain.
#' @param seed Random seed for this chain.
#' @param work_dir Directory for McCOIL temp traces.
#' @param output Trace filename (under `work_dir`) for this chain.
#' @inheritParams THEREALMcCOIL_wrapper
#'
#' @return A data frame of the raw per-iteration trace, one row per iteration
#'   plus the trailing acceptance-count row.
#' @keywords internal
run_mccoil_chain <- function(mccoil_input,
                             model,
                             maxCOI,
                             threshold_ind,
                             threshold_site,
                             totalrun,
                             burnin,
                             M0,
                             e1,
                             e2,
                             err_method,
                             relatedness = "none",
                             min_strain_weight = 0,
                             seed,
                             work_dir,
                             output) {
  # The compiled McCOIL code draws from R's RNG stream via GetRNGstate(), so
  # seeding immediately before the .C() call fixes the chain reproducibly.
  set.seed(seed)
  if (model == "categorical") {
    run_mccoil_categorical(
      mccoil_input,
      maxCOI = maxCOI,
      threshold_ind = threshold_ind,
      threshold_site = threshold_site,
      totalrun = totalrun,
      burnin = burnin,
      M0 = M0,
      e1 = e1,
      e2 = e2,
      err_method = err_method,
      path = work_dir,
      output = output
    )
  } else {
    run_mccoil_proportional(
      mccoil_input$a1,
      mccoil_input$a2,
      maxCOI = maxCOI,
      totalrun = totalrun,
      burnin = burnin,
      M0 = M0,
      relatedness = relatedness,
      min_strain_weight = min_strain_weight,
      path = work_dir,
      output = output
    )
  }
  utils::read.table(file.path(work_dir, output), header = FALSE)
}

#' Run several independent McCOIL chains into `work_dir`
#'
#' Prepares the model input once, then runs `n_chains` chains with seeds
#' `seed, seed + 1, ...`. Chains are independent and write to distinct trace
#' files in `work_dir`, so up to `threads` of them run in parallel forks; on
#' Windows, where forking is unavailable, they run sequentially. Each chain
#' seeds itself, so results are identical either way.
#'
#' @param df Output of `read_and_preprocess_snp_call()`.
#' @param model `"categorical"` or `"proportional"`.
#' @param work_dir Directory for McCOIL temp traces (typically under
#'   `tempdir()`).
#' @param output Base filename for chain 1, written under `work_dir`; later
#'   chains append a `_chain<i>` suffix.
#' @inheritParams THEREALMcCOIL_wrapper
#'
#' @return A list with `traces` (per-chain trace data frames, chain 1 first)
#'   and `summary_path`, the summary file written by chain 1.
#' @keywords internal
run_mccoil_chains <- function(df,
                              model = "categorical",
                              maxCOI = 25,
                              threshold_ind = 20,
                              threshold_site = 20,
                              totalrun = 10000,
                              burnin = 1000,
                              M0 = "1,5,15",
                              e1 = 0.05,
                              e2 = 0.05,
                              err_method = 1,
                              relatedness = "none",
                              min_strain_weight = 0,
                              seed = 321,
                              n_chains = 3,
                              threads = 1,
                              work_dir,
                              output = "McCOIL_out.txt") {
  if (!model %in% c("categorical", "proportional")) {
    stop("--model must be one of categorical|proportional", call. = FALSE)
  }
  # err_method 2 draws error rates without regard to the data; the proportional
  # model estimates its own noise, so only 1 applies to it.
  if (!err_method %in% c(1, 3)) {
    stop("--err_method must be one of 1|3", call. = FALSE)
  }
  if (model == "proportional" && err_method != 1) {
    stop("--err_method must be 1 for the proportional model", call. = FALSE)
  }
  if (!relatedness %in% c("none", "population", "sample")) {
    stop("--relatedness must be one of none|population|sample", call. = FALSE)
  }
  # het/hom calls alone cannot separate more strains from more related ones
  if (model == "categorical" && relatedness != "none") {
    stop("--relatedness applies only to the proportional model", call. = FALSE)
  }
  if (!is.numeric(min_strain_weight) || length(min_strain_weight) != 1 ||
      is.na(min_strain_weight) || min_strain_weight < 0 || min_strain_weight >= 0.5) {
    stop("--min_strain_weight must be a number from 0 up to 0.5", call. = FALSE)
  }
  if (model == "categorical" && min_strain_weight != 0) {
    stop("--min_strain_weight applies only to the proportional model", call. = FALSE)
  }
  n_chains <- as.integer(n_chains)
  if (is.na(n_chains) || n_chains < 1L) {
    stop("--n_chains must be a positive integer", call. = FALSE)
  }
  starts <- mccoil_chain_starts(M0, n_chains, maxCOI)
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

  mccoil_input <- if (model == "categorical") {
    prep_input_categorical(df)
  } else {
    prep_input_prop(df)
  }

  # Chain 1 keeps the base filename; its summary supplies the parameter names.
  chains <- seq_len(n_chains)
  output_names <- ifelse(
    chains == 1L,
    output,
    paste0(sub("\\.txt$", "", output), "_chain", chains, ".txt")
  )
  seeds <- seed + chains - 1

  run_chain <- function(i) {
    run_mccoil_chain(
      mccoil_input,
      model = model,
      maxCOI = maxCOI,
      threshold_ind = threshold_ind,
      threshold_site = threshold_site,
      totalrun = totalrun,
      burnin = burnin,
      M0 = starts[i],
      e1 = e1,
      e2 = e2,
      err_method = err_method,
      relatedness = relatedness,
      min_strain_weight = min_strain_weight,
      seed = seeds[i],
      work_dir = work_dir,
      output = output_names[i]
    )
  }

  # Each chain seeds itself before sampling, so results do not depend on how
  # many run at once.
  cores <- min(as.integer(threads), n_chains)
  traces <- if (cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(chains, run_chain, mc.cores = cores)
  } else {
    lapply(chains, run_chain)
  }

  failed <- which(!vapply(traces, is.data.frame, logical(1)))
  if (length(failed) > 0) {
    condition <- attr(traces[[failed[1]]], "condition")
    stop(
      "McCOIL chain(s) ", paste(failed, collapse = ", "), " failed: ",
      if (is.null(condition)) "unknown error" else conditionMessage(condition),
      call. = FALSE
    )
  }

  list(
    traces = traces,
    summary_path = file.path(work_dir, paste0(output, "_summary.txt"))
  )
}

#' Assemble post-burn-in McCOIL draws across chains
#'
#' @param traces Per-chain trace data frames from [run_mccoil_chains()].
#' @param summary_path Path to the `*_summary.txt` written by chain 1, used for
#'   the parameter names and their order in the traces.
#' @inheritParams THEREALMcCOIL_wrapper
#'
#' @return A list with `draws` (iteration x chain x variable array) and the
#'   `coi_names` and `freq_names` it covers.
#' @keywords internal
mccoil_draws <- function(traces, summary_path, totalrun, burnin) {
  summary_df <- utils::read.table(
    summary_path,
    sep = "\t",
    header = TRUE,
    colClasses = c(name = "character")
  )
  coi_names <- summary_df$name[summary_df$CorP == "C"]
  freq_names <- summary_df$name[summary_df$CorP == "P"]
  err_names <- summary_df$name[!summary_df$CorP %in% c("C", "P")]
  n <- length(coi_names)
  k <- length(freq_names)
  n_err <- length(err_names)

  # Trace layout: column 1 is the iteration index; columns 2:(n + 1) are COI
  # per specimen; the next k are allele frequency per locus; any remaining
  # columns are error parameters. Rows 1:totalrun are iterations (the trailing
  # acceptance-count row is excluded); the first `burnin` are dropped.
  keep_rows <- (burnin + 1):totalrun
  keep_cols <- 2:(1 + n + k + n_err)
  var_names <- c(
    paste0("coi[", coi_names, "]"),
    paste0("freq[", freq_names, "]"),
    err_names
  )

  draws <- array(
    NA_real_,
    dim = c(length(keep_rows), length(traces), length(var_names)),
    dimnames = list(iteration = NULL, chain = NULL, variable = var_names)
  )
  for (i in seq_along(traces)) {
    draws[, i, ] <- as.matrix(traces[[i]][keep_rows, keep_cols])
  }
  list(draws = draws, coi_names = coi_names, freq_names = freq_names)
}

#' Compute MCMC convergence diagnostics across McCOIL chains
#'
#' @param draws Output of [mccoil_draws()].
#'
#' @return A data frame of convergence diagnostics, one row per parameter.
#' @keywords internal
prepare_mccoil_convergence_output <- function(draws) {
  check_suggested_pkg("posterior", "MCMC convergence diagnostics")
  summarize_convergence_draws(posterior::as_draws_array(draws$draws))
}

#' Format pooled McCOIL draws into PGE COI and SLAF tables
#'
#' Estimates are posterior medians over the post-burn-in draws of all chains.
#' Each SLAF row is the non-reference allele of one SNP, named
#' `snp_name:seq_base` in `variant`.
#'
#' @param draws Output of [mccoil_draws()].
#' @param alleles Output of [mccoil_alt_alleles()].
#' @return A list with `slaf` (`variant`, `snp_name`, `ref_base`, `seq_base`,
#'   `freq`) and `coi` tibbles.
#' @keywords internal
format_mccoil_output <- function(draws, alleles) {
  med <- apply(draws$draws, 3, stats::median)
  idx <- match(draws$freq_names, alleles$snp_name)
  list(
    slaf = tibble::tibble(
      variant = paste0(draws$freq_names, ":", alleles$alt_base[idx]),
      snp_name = draws$freq_names,
      ref_base = alleles$ref_base[idx],
      seq_base = alleles$alt_base[idx],
      freq = unname(med[paste0("freq[", draws$freq_names, "]")])
    ),
    coi = tibble::tibble(
      specimen_name = draws$coi_names,
      coi = unname(med[paste0("coi[", draws$coi_names, "]")])
    )
  )
}

#' Write formatted McCOIL output
#'
#' @param df_formated List from `format_mccoil_output()`.
#' @param slaf_path SLAF TSV path (`variant`, `snp_name`, `ref_base`,
#'   `seq_base`, `freq`).
#' @param coi_path COI TSV path (`specimen_name`, `coi`).
#' @keywords internal
write_mccoil_output <- function(df_formated, slaf_path, coi_path) {
  readr::write_tsv(df_formated$slaf, slaf_path)
  readr::write_tsv(df_formated$coi, coi_path)
}

#' Remove McCOIL intermediate files from a working directory
#'
#' @param work_dir Directory that may contain `McCOIL*` traces.
#' @keywords internal
clean_up_mccoil <- function(work_dir) {
  if (!dir.exists(work_dir)) {
    return(invisible(NULL))
  }
  traces <- list.files(work_dir, pattern = "^McCOIL", full.names = TRUE)
  if (length(traces) > 0) {
    invisible(file.remove(traces))
  }
  invisible(NULL)
}

mccoil_blank <- function(x) {
  missing(x) || is.null(x) || (is.character(x) && !nzchar(x))
}

#' Estimate COI and allele frequencies with THEREALMcCOIL
#'
#' Runs THEREALMcCOIL MCMC on SNP calls to estimate per-specimen COI and
#' single-locus allele frequencies. Compiled C routines (`McCOIL_categorical`,
#' `McCOIL_prop`) are linked at package install time. Requires **posterior**
#' (Suggests) for convergence diagnostics.
#'
#' ## Inputs
#'
#' - **`snp_calls`**: SNP-calls TSV (at least `specimen_name`, `snp_name`,
#'   `reads`, `ref_base`, `seq_base`; typically also `target_name`, `pos`,
#'   `he`). See `vignette("input-formats", package = "PGEcore")`.
#'
#' ## Outputs
#'
#' - **`slaf_output`**: Single-locus allele frequencies (`variant`, `snp_name`,
#'   `ref_base`, `seq_base`, `freq`). One row per SNP giving the frequency of
#'   its non-reference allele, with `variant` written as `snp_name:seq_base`.
#'   The reference allele's frequency is `1 - freq`. Both models use only
#'   biallelic SNPs whose reference base is observed; other SNPs are dropped
#'   with a warning.
#' - **`coi_output`**: COI estimates (`specimen_name`, `coi`).
#'
#' Both are posterior medians over the post-burn-in draws of all chains.
#' - **`convergence_output`**: MCMC diagnostics (`variable`, `mean`, `median`,
#'   `sd`, `q5`, `q95`, `rhat`, `ess_bulk`, `ess_tail`), including the error,
#'   noise and relatedness parameters the model estimates.
#'
#' ## Running
#'
#' ```r
#' THEREALMcCOIL_wrapper(
#'   snp_calls = "snp_calls.tsv",
#'   slaf_output = "slaf.tsv",
#'   coi_output = "coi.tsv"
#' )
#' ```
#'
#' ```bash
#' Rscript exec/THEREALMcCOIL_wrapper \
#'   --snp_calls snp_calls.tsv \
#'   --slaf_output slaf.tsv \
#'   --coi_output coi.tsv
#' ```
#'
#' @param snp_calls Path to SNP-calls TSV. See *Inputs*.
#' @param slaf_output Output TSV of allele frequencies. See *Outputs*.
#' @param coi_output Output TSV of COI estimates. See *Outputs*.
#' @param model `"categorical"` (heterozygous/homozygous calls) or
#'   `"proportional"` (allele read counts, with each sample's strain
#'   proportions shared across loci and read noise estimated).
#' @param maxCOI Upper bound for COI.
#' @param threshold_ind Minimum sites per sample (categorical model).
#' @param threshold_site Minimum samples per locus (categorical model).
#' @param totalrun Total MCMC iterations.
#' @param burnin Burn-in iterations.
#' @param M0 Starting COI: one value for every chain, or one per chain as a
#'   vector or comma-separated string (default `"1,5,15"`, for 3 chains).
#'   Spread starts let R-hat reveal a chain that has not converged.
#' @param e1 Probability of calling homozygous loci heterozygous (categorical).
#' @param e2 Probability of calling heterozygous loci homozygous (categorical).
#' @param err_method `1`: treat `e1`/`e2` as constants; `3`: estimate them with
#'   COI and allele frequencies (categorical model).
#' @param relatedness How related a sample's strains may be (proportional
#'   model). `"none"` (default) treats strains as unrelated, which under-counts
#'   COI when strains share much of their genome, as after cotransmission.
#'   `"population"` estimates one relatedness for all samples; `"sample"`
#'   estimates one per sample. Relatedness is reported in the convergence
#'   output as `r` (or `r[<specimen>]`, with its Beta prior's `r_a` and `r_b`).
#' @param min_strain_weight Smallest strain proportion the proportional model
#'   may fit; `0` (default) for no limit. A small floor such as `0.02` stops
#'   the model adding strains too small to be supported by the read counts.
#' @param seed Random seed for the first chain; chain `i` uses `seed + i - 1`.
#' @param n_chains Number of independent MCMC chains. More than one chain is
#'   required for the Gelman-Rubin R-hat diagnostic.
#' @param threads Cores used to run chains simultaneously (capped at
#'   `n_chains`).
#' @param convergence_summary_output Output TSV of the run-level convergence
#'   summary. See *Outputs*.
#' @param convergence_output Output TSV of MCMC convergence diagnostics. See
#'   *Outputs*.
#'
#' @return A list with `slaf`, `coi` and `convergence` (invisibly after writing
#'   outputs).
#'
#' @seealso `vignette("input-formats", package = "PGEcore")`
#'
#' @export
THEREALMcCOIL_wrapper <- function(snp_calls,
                                  slaf_output,
                                  coi_output,
                                  model = "categorical",
                                  maxCOI = 25L,
                                  threshold_ind = 20L,
                                  threshold_site = 20L,
                                  totalrun = 10000L,
                                  burnin = 1000L,
                                  M0 = "1,5,15",
                                  e1 = 0.05,
                                  e2 = 0.05,
                                  err_method = 1L,
                                  relatedness = "none",
                                  min_strain_weight = 0,
                                  seed = 321L,
                                  n_chains = 3L,
                                  threads = 1L,
                                  convergence_output = "convergence_diag.tsv",
                                  convergence_summary_output =
                                    "convergence_summary.tsv") {
  if (mccoil_blank(snp_calls)) {
    stop("--snp_calls must be set", call. = FALSE)
  }
  if (mccoil_blank(slaf_output)) {
    stop("--slaf_output must be set", call. = FALSE)
  }
  if (mccoil_blank(coi_output)) {
    stop("--coi_output must be set", call. = FALSE)
  }
  if (mccoil_blank(convergence_output)) {
    stop("--convergence_output must be set", call. = FALSE)
  }
  # Fail before the MCMC runs rather than after, when diagnostics are written.
  check_suggested_pkg("posterior", "MCMC convergence diagnostics")

  df <- read_and_preprocess_snp_call(snp_calls)
  work_dir <- tempfile("McCOIL_")
  dir.create(work_dir)
  on.exit(clean_up_mccoil(work_dir), add = TRUE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

  chains <- run_mccoil_chains(
    df,
    model = model,
    maxCOI = maxCOI,
    threshold_ind = threshold_ind,
    threshold_site = threshold_site,
    totalrun = totalrun,
    burnin = burnin,
    M0 = M0,
    e1 = e1,
    e2 = e2,
    err_method = err_method,
    relatedness = relatedness,
    min_strain_weight = min_strain_weight,
    seed = seed,
    n_chains = n_chains,
    threads = threads,
    work_dir = work_dir,
    output = "McCOIL_out.txt"
  )
  draws <- mccoil_draws(
    chains$traces,
    chains$summary_path,
    totalrun = totalrun,
    burnin = burnin
  )
  df_formated <- format_mccoil_output(draws, mccoil_alt_alleles(df))
  write_mccoil_output(df_formated, slaf_output, coi_output)

  convergence <- prepare_mccoil_convergence_output(draws)
  readr::write_tsv(convergence, convergence_output)
  convergence_summary <- summarize_convergence_run(convergence)
  readr::write_tsv(convergence_summary, convergence_summary_output)

  invisible(c(df_formated, list(
    convergence = convergence, convergence_summary = convergence_summary
  )))
}
