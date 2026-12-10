# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: MPL-2.0

## Differential abundance
# Models comparing two groups of samples, with Benjamini-Hochberg correction
# across the taxa that produced a p-value. Four methods:
#
# - nb_glm: a negative-binomial GLM per taxon (MASS::glm.nb) on the observed
#   integer read counts, with a library-size offset. There are no pseudocounts.
# - clr_welch: Welch's two-sample t-test per taxon (stats::t.test) on centred
#   log-ratios, over the taxa that pass `min_prevalence`, after their zeros are
#   replaced by zCompositions::cmultRepl (Bayesian-multiplicative, for counts).
#   The estimate is a difference in CLR units, not a fold change.
# - multinomial and dirichlet_multinomial: one joint model of each sample's
#   vector of counts (MGLM::MGLMreg.fit, dist "MN" or "DM"), conditioned on the
#   sample's read total, so there is no offset and no pseudocount. The estimate
#   is the change in a taxon's log ratio to a reference taxon. The
#   Dirichlet-multinomial also estimates each group's overdispersion.
#
# Count matrices here are samples x taxa, as everywhere else in `Analysis`.
# Anything that is not a non-negative integer count is refused rather than
# rounded. A taxon whose fit fails is reported with its reason and kept out of
# the multiple-testing family; it never receives a stand-in p-value.
module Differential

using DataFrames, RCall
using ..RRuntime: with_r_lock
using ..Analysis: _palette_hex, R_WAIT_SECONDS
export DifferentialConfig, ScalingRefusal, MASSUnavailable, ZCompositionsUnavailable,
       GlmGamPoiUnavailable, MGLMUnavailable, OFFSET_METHODS, METHODS,
       COMPOSITIONAL_METHODS, MAX_COMPOSITIONAL_TAXA, DISPERSIONS, tss_factors,
       rle_factors, size_factors, bh_adjust, validate_counts, replace_zeros,
       clr_transform, fit_nb, fit_welch, fit_mglm, fit_multinomial, differential_abundance,
       volcano_chart, MN_DISPERSION_ALPHA

# The joint compositional models, fitted by MGLM against a reference taxon.
const COMPOSITIONAL_METHODS = ("multinomial", "dirichlet_multinomial")

# Methods accepted under `analysis.differential.method`.
const METHODS = ("nb_glm", "clr_welch", COMPOSITIONAL_METHODS...)

# At most this many taxa enter one MGLM fit. Its information matrix is dense,
# (2 x taxa) squared, and MGLM forms and eigen-decomposes it on every fit: on
# 40 samples a fit of about 450 taxa took 3 to 6 seconds on one core, and the
# cost grows with the cube of the taxa. A larger table is refused with a
# pointer to `min_prevalence`, never cut down silently.
const MAX_COMPOSITIONAL_TAXA = 1000

# The multinomial is rejected for the counts, and its rows are marked, when
# Pearson's goodness-of-fit test of the fitted group compositions has a p-value
# below this. Sampling alone then does not explain how much the samples vary,
# so the multinomial standard errors are too small, by about the square root of
# the Pearson ratio.
const MN_DISPERSION_ALPHA = 0.05

# MGLMreg.fit's own iteration cap. A fit that reaches it has not converged
# and is refused.
const MGLM_MAXITERS = 150

# The Dirichlet-multinomial's overdispersion multiplies a count's multinomial
# variance by 1 + (m - 1) theta, for a sample of m reads. When that excess is
# below this fraction at a group's mean read total, the counts show no
# overdispersion there: the group's concentration has no finite estimate and
# MGLM stops while it is still growing, so this flag depends on where it
# stopped. A log-ratio contrast does not depend on a group's concentration, so
# the rows keep their statistics and are marked `boundary`, as `nb_glm` does
# at its theta bound. Only when both groups are flat are the contrasts the
# multinomial ones (the tests check estimates to 1e-4 and standard errors at
# most 1% larger); with one overdispersed group they are not, and the
# multinomial would understate that group's variance. MGLM's own check may
# instead call such a fit a saddle point, because the information is nearly
# flat along the growing concentration; that refusal stands, and its reason
# says which group is flat.
const DM_EXCESS_FLOOR = 0.01

# What `nb_glm` does and how it tests, accepted under
# `analysis.differential.dispersion`: `"glm_nb"` fits each taxon with
# MASS::glm.nb and its maximum-likelihood theta; `"glmGamPoi"` fits one
# glmGamPoi::glm_gp across the taxa and reports glmGamPoi::test_de's own
# quasi-likelihood F-test on that fit, with each taxon's dispersion shrunk
# toward the cross-taxon trend. The second shares information across taxa,
# which steadies low-count taxa and small studies. `"glmGamPoi"` is refused
# for `clr_welch`.
const DISPERSIONS = ("glm_nb", "glmGamPoi")

# Offset (size factor) methods accepted under `analysis.differential.offset`.
const OFFSET_METHODS = ("tss", "rle")

# Above this the NB dispersion parameter has run to its upper bound: the counts
# show no overdispersion and the model has collapsed to a Poisson. Below the
# lower bound the dispersion is degenerate the other way.
const THETA_UPPER = 1e7
const THETA_LOWER = 1e-8

# zCompositions::cmultRepl's default `frac`, as in Martín-Fernández et al. (2003).
const DEFAULT_DELTA = 0.65

"""
    DifferentialConfig(offset="tss", min_prevalence=0.0; method="nb_glm",
                       replacement_delta=0.65, dispersion="glm_nb",
                       mn_reference_taxon=nothing)

Settings for one differential abundance analysis, read from
`analysis.differential` in the pipeline config. `method` is `"nb_glm"`,
`"clr_welch"`, `"multinomial"` or `"dirichlet_multinomial"`. `offset` names the
size factor method (`"tss"` or `"rle"`) and is used by `nb_glm` only: a
library-size offset has no meaning for a test on log-ratios, which are already
free of library size, nor for the two compositional models, which condition on
each sample's total.
`mn_reference_taxon` names the taxon every compositional estimate is a log
ratio against; `nothing` or blank text selects the fitted taxon with the most
reads. It is stripped of surrounding whitespace, and refused for the other
methods.
`min_prevalence` is the fraction of samples, in [0, 1], in which a taxon must
have at least one read to be tested. `replacement_delta`, in (0, 1), is the
`frac` passed to `zCompositions::cmultRepl` by `clr_welch`: an imputed proportion
above its taxon's smallest observed proportion is lowered to this fraction of it.
`dispersion` names what `nb_glm` does and how it tests (`"glm_nb"` or
`"glmGamPoi"`): `"glm_nb"` (the default) fits `MASS::glm.nb` per taxon with
its maximum-likelihood theta and Wald-tests the group coefficient;
`"glmGamPoi"` fits one `glmGamPoi::glm_gp` across the taxa passing
`min_prevalence`, with overdispersion shrinkage toward the cross-taxon trend,
and reports `glmGamPoi::test_de`'s quasi-likelihood F-test of the group
contrast — glmGamPoi's own published inference (Lund et al., 2012) — with its
log2 fold changes. `"glmGamPoi"` is refused for `clr_welch`.
Method and offset names are stripped and lowercased; dispersion names are
stripped and matched without regard to case, then stored as `"glm_nb"` or
`"glmGamPoi"`. Throws `ArgumentError` for unsupported names, incompatible
method and dispersion choices, or non-finite or out-of-range fractions,
including settings unused by the selected method.
"""
struct DifferentialConfig
    method            :: String
    offset            :: String
    min_prevalence    :: Float64
    replacement_delta :: Float64
    dispersion        :: String
    mn_reference_taxon :: Union{Nothing,String}
    function DifferentialConfig(offset::AbstractString="tss", min_prevalence::Real=0.0;
                                method::AbstractString="nb_glm",
                                replacement_delta::Real=DEFAULT_DELTA,
                                dispersion::AbstractString="glm_nb",
                                mn_reference_taxon::Union{Nothing,AbstractString}=nothing)
        m = lowercase(strip(String(method)))
        m in METHODS || throw(ArgumentError(
            "analysis.differential.method must be one of $(join(METHODS, ", ")), not '$method'"))
        o = lowercase(strip(String(offset)))
        o in OFFSET_METHODS || throw(ArgumentError(
            "analysis.differential.offset must be one of $(join(OFFSET_METHODS, ", ")), not '$offset'"))
        d = strip(String(dispersion))
        di = findfirst(s -> lowercase(s) == lowercase(d), DISPERSIONS)
        di === nothing && throw(ArgumentError(
            "analysis.differential.dispersion must be one of $(join(DISPERSIONS, ", ")), not '$dispersion'"))
        d = DISPERSIONS[di]
        (d == "glm_nb" || m == "nb_glm") || throw(ArgumentError(
            "analysis.differential.dispersion is a negative-binomial setting, but method is " *
            "'$m'; only nb_glm has a dispersion to choose"))
        (isfinite(min_prevalence) && 0 <= min_prevalence <= 1) || throw(ArgumentError(
            "analysis.differential.min_prevalence must be a fraction in [0, 1], not $min_prevalence"))
        (isfinite(replacement_delta) && 0 < replacement_delta < 1) || throw(ArgumentError(
            "analysis.differential.replacement_delta must be in (0, 1), not $replacement_delta"))
        ref = isnothing(mn_reference_taxon) ? "" : strip(String(mn_reference_taxon))
        (isempty(ref) || m in COMPOSITIONAL_METHODS) || throw(ArgumentError(
            "analysis.differential.mn_reference_taxon applies to method multinomial or " *
            "dirichlet_multinomial, but method is '$m'; only those models have a reference taxon"))
        new(m, o, Float64(min_prevalence), Float64(replacement_delta), d,
            isempty(ref) ? nothing : String(ref))
    end
end

"""
    ScalingRefusal(method, reason)

Raised when a size factor method cannot be computed on the data it was given,
for instance total-sum scaling on an empty sample. The reason names the sample
or the property at fault.
"""
struct ScalingRefusal <: Exception
    method :: String
    reason :: String
end

Base.showerror(io::IO, e::ScalingRefusal) =
    print(io, "$(uppercase(e.method)) scaling refused: $(e.reason)")

"""
    MASSUnavailable()

Raised when the R package MASS, which provides `glm.nb`, cannot be loaded.
"""
struct MASSUnavailable <: Exception end

Base.showerror(io::IO, ::MASSUnavailable) = print(io,
    "the R package MASS is not available, so negative-binomial models cannot be " *
    "fitted; install R with its recommended packages (MASS ships with them)")

"""
    ZCompositionsUnavailable()

Raised when the R package zCompositions, which provides `cmultRepl`, cannot be
loaded.
"""
struct ZCompositionsUnavailable <: Exception end

Base.showerror(io::IO, ::ZCompositionsUnavailable) = print(io,
    "the R package zCompositions is not available, so zeros cannot be replaced for " *
    "clr_welch; restore the R library from renv.lock (Rscript -e 'renv::restore()')")

"""
    GlmGamPoiUnavailable()

Raised when the R package glmGamPoi, which provides the shrunken dispersion
trend that `analysis.differential.dispersion: glmGamPoi` asks for, cannot be
loaded. There is no fallback to another dispersion estimator: the method is
refused outright.
"""
struct GlmGamPoiUnavailable <: Exception end

Base.showerror(io::IO, ::GlmGamPoiUnavailable) = print(io,
    "the R package glmGamPoi is not available, so the shrunken dispersion cannot be " *
    "fitted; restore the pinned R library (Rscript -e 'renv::restore()') " *
    "or use analysis.differential.dispersion: glm_nb")

"""
    MGLMUnavailable()

Raised when the R package MGLM, which fits the `dirichlet_multinomial` model,
cannot be loaded. No other method is substituted. (`multinomial` has a closed
form and does not need MGLM.)
"""
struct MGLMUnavailable <: Exception end

Base.showerror(io::IO, ::MGLMUnavailable) = print(io,
    "the R package MGLM is not available, so the Dirichlet-multinomial model cannot be " *
    "fitted; restore the pinned R library (Rscript -e 'renv::restore()')")

"""
    _geomean(x) -> Float64

Geometric mean of a vector of positive numbers.
"""
_geomean(x) = exp(sum(log.(x)) / length(x))

"""
    _median(x) -> Float64

Median of a non-empty vector, the mean of the two middle values when its length
is even.
"""
function _median(x)
    s = sort(collect(Float64, x))
    m = length(s) ÷ 2
    isodd(length(s)) ? s[m + 1] : (s[m] + s[m + 1]) / 2
end

"""
    tss_factors(counts, samples) -> Vector{Float64}

Total-sum scaling factors, one per row of the samples x taxa matrix `counts`:
each sample's library size divided by the geometric mean of all library sizes,
so the factors have geometric mean 1. Throws `ScalingRefusal` naming the first
sample with no reads.
"""
function tss_factors(counts::AbstractMatrix{<:Real}, samples::AbstractVector{<:AbstractString})
    lib = vec(sum(counts; dims=2))
    for (i, l) in enumerate(lib)
        l > 0 || throw(ScalingRefusal("tss",
            "sample '$(samples[i])' has no reads, so it has no library size to scale by"))
    end
    lib ./ _geomean(lib)
end

"""
    rle_factors(counts, samples) -> Vector{Float64}

Relative log expression (median-of-ratios) scaling factors, one per row of the
samples x taxa matrix `counts`. Each sample's factor is the median, over the
taxa with at least one read in every sample, of its count divided by that
taxon's geometric mean across samples; the factors are then centred to
geometric mean 1. Throws `ScalingRefusal` when no taxon is present in every
sample, since every geometric mean would then be zero.
"""
function rle_factors(counts::AbstractMatrix{<:Real}, samples::AbstractVector{<:AbstractString})
    size(counts, 1) == length(samples) ||
        throw(ArgumentError("$(length(samples)) sample names for $(size(counts, 1)) rows"))
    shared = [j for j in axes(counts, 2) if all(>(0), view(counts, :, j))]
    isempty(shared) && throw(ScalingRefusal("rle",
        "no taxon has reads in every sample, so the per-taxon geometric mean the " *
        "median-of-ratios needs is zero for all of them; use offset: tss"))
    sub = Float64.(counts[:, shared])
    gm = [_geomean(view(sub, :, j)) for j in axes(sub, 2)]
    raw = [_median(view(sub, i, :) ./ gm) for i in axes(sub, 1)]
    raw ./ _geomean(raw)
end

"""
    size_factors(counts, samples, method) -> Vector{Float64}

Size factors by the named `method` (`"tss"` or `"rle"`).
"""
function size_factors(counts::AbstractMatrix{<:Real}, samples::AbstractVector{<:AbstractString},
                      method::AbstractString)
    method == "tss" && return tss_factors(counts, samples)
    method == "rle" && return rle_factors(counts, samples)
    throw(ArgumentError("unknown offset method '$method'; expected one of $(join(OFFSET_METHODS, ", "))"))
end

"""
    bh_adjust(p) -> Vector{Float64}

Benjamini-Hochberg adjusted p-values, matching R's `p.adjust(p, "BH")`. Every
input must be a finite probability in [0, 1]; anything else throws an
`ArgumentError` rather than being dropped, because dropping it would silently
shrink the family. An empty input gives an empty result.
"""
function bh_adjust(p::AbstractVector{<:Real})
    n = length(p)
    n == 0 && return Float64[]
    for (i, x) in enumerate(p)
        (isfinite(x) && 0 <= x <= 1) || throw(ArgumentError(
            "p-value $i is $x: Benjamini-Hochberg needs finite probabilities in [0, 1]"))
    end
    order = sortperm(p; rev=true)
    out = Vector{Float64}(undef, n)
    running = 1.0
    for (k, idx) in enumerate(order)
        rank = n - k + 1
        running = min(running, n / rank * Float64(p[idx]))
        out[idx] = min(running, 1.0)
    end
    out
end

"""
    validate_counts(counts, samples, taxa) -> Nothing

Check that every entry of the samples x taxa matrix `counts` is a finite,
non-negative integer. Throws an `ArgumentError` naming the first offending
sample and taxon: the models are defined on read counts, and a normalised,
rarefied-and-averaged or pseudocounted value would be silently misfitted.
"""
function validate_counts(counts::AbstractMatrix{<:Real}, samples::AbstractVector{<:AbstractString},
                         taxa::AbstractVector{<:AbstractString})
    size(counts) == (length(samples), length(taxa)) || throw(ArgumentError(
        "count matrix is $(size(counts)) but there are $(length(samples)) samples and $(length(taxa)) taxa"))
    for j in axes(counts, 2), i in axes(counts, 1)
        x = counts[i, j]
        (isfinite(x) && x >= 0 && isinteger(x)) || throw(ArgumentError(
            "the count for taxon '$(taxa[j])' in sample '$(samples[i])' is $x: the " *
            "models are defined on non-negative integer read counts"))
    end
    nothing
end

# The per-taxon fit loop. Variables are prefixed `da_` so they cannot collide
# with another analysis's globals, and are removed afterwards.
const _FIT_R = raw"""
da_g <- factor(da_group, levels = da_levels)
da_term <- paste0("da_g", da_levels[2])
da_n <- ncol(da_counts)
da_result <- data.frame(status = rep("ok", da_n), note = rep("", da_n),
                        estimate = rep(NA_real_, da_n), se = rep(NA_real_, da_n),
                        statistic = rep(NA_real_, da_n), pvalue = rep(NA_real_, da_n),
                        theta = rep(NA_real_, da_n), stringsAsFactors = FALSE)
# "glmGamPoi": one glmGamPoi::glm_gp fit across all taxa supplies glmGamPoi's
# own published inference -- glmGamPoi::test_de's quasi-likelihood F-test of
# the group coefficient. glm_gp refits the coefficients at its cross-taxon
# dispersion trend and shrinks each taxon's quasi-likelihood dispersion by
# empirical Bayes. glm_gp works genes x samples, so the counts are transposed,
# and size_factors takes the linear size factor (the per-taxon fits below use
# its log as their offset). The contrast reaches test_de as numeric weights on
# the design's columns, never as text: test_de parses and evaluates a text
# contrast as R code, so a condition label such as "run-B" or "grpB/run_2"
# would stop it, and a label that reads as R code would run. A fit- or
# test-level error fails every taxon. No fallback to another dispersion
# estimator or significance test is permitted.
da_glp <- NULL
da_glp_failed <- ""
if (da_use_glp) {
  da_design <- model.matrix(~ da_g)
  da_contrast <- as.numeric(colnames(da_design) == da_term)
  da_gp <- tryCatch(
    glmGamPoi::glm_gp(t(da_counts), design = da_design,
                      size_factors = exp(da_offset), overdispersion_shrinkage = TRUE),
    error = function(e) e)
  if (inherits(da_gp, "error")) {
    da_glp_failed <- paste("glm_gp stopped with an error:", conditionMessage(da_gp))
  } else {
    da_glp <- tryCatch(
      glmGamPoi::test_de(da_gp, contrast = da_contrast, max_lfc = Inf, compute_lfc_se = TRUE),
      error = function(e) e)
    if (inherits(da_glp, "error")) {
      da_glp_failed <- paste("test_de stopped with an error:", conditionMessage(da_glp))
      da_glp <- NULL
    } else if (nrow(da_glp) != da_n) {
      da_glp_failed <- "test_de returned no row for each taxon"
      da_glp <- NULL
    }
  }
}
for (da_j in seq_len(da_n)) {
  if (nzchar(da_glp_failed)) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- da_glp_failed
    next
  }
  da_y <- da_counts[, da_j]
  if (length(unique(da_y)) < 2L) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- "the counts are constant across samples: there is nothing to estimate"
    next
  }
  # Complete separation: with no reads in every sample of one group the group
  # coefficient runs off to infinity and its test loses its footing. That p is
  # not evidence of no difference, so the taxon is refused with its reason.
  da_absent <- levels(da_g)[vapply(levels(da_g), function(l) all(da_y[da_g == l] == 0), logical(1))]
  if (length(da_absent) > 0L) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- paste0("no reads in any '", da_absent[[1]], "' sample (complete ",
                                      "separation): the fold change is unbounded and ",
                                      if (da_use_glp) "its test" else "the Wald test",
                                      " is undefined, so no p-value is reported")
    next
  }
  if (da_use_glp) {
    # glmGamPoi's own test on its own fit. `lfc` is the log2 fold change of
    # the group contrast and `lfc_se` its standard error; both are converted
    # to the natural-log scale so every method reports one effect scale. The
    # reported theta is the inverse of glm_gp's negative-binomial
    # overdispersion for the taxon (`overdispersions`: variance = mu + mu^2 *
    # overdispersion), the same parameter glm.nb's theta inverts. It is the
    # taxon's own estimate before shrinkage: the coefficients and the F-test's
    # reduced fit use the cross-taxon trend, and the F ratio divides by the
    # shrunken quasi-likelihood dispersion; only lfc_se, from predict(), is
    # weighted by this estimate. Zero overdispersion is the Poisson boundary:
    # the row is marked, as under glm_nb, and keeps its statistics, since the
    # test does not read it. An unusable overdispersion fails only its own
    # taxon.
    da_od <- da_gp[["overdispersions"]][da_j]
    if (!is.finite(da_od) || da_od < 0) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- "the negative-binomial overdispersion for this taxon is not usable"
      next
    }
    da_est <- da_glp[["lfc"]][da_j] * log(2)
    da_se <- da_glp[["lfc_se"]][da_j] * log(2)
    da_stat <- da_glp[["f_statistic"]][da_j]
    da_p <- da_glp[["pval"]][da_j]
    if (!is.finite(da_est) || !is.finite(da_se) || !is.finite(da_stat) ||
        !is.finite(da_p) || da_p < 0 || da_p > 1) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- "the fit returned a non-finite estimate, standard error or p-value"
      next
    }
    da_result[da_j, c("estimate", "se", "statistic", "pvalue", "theta")] <-
      c(da_est, da_se, da_stat, da_p, 1 / da_od)
    if (da_od == 0) {
      da_result[da_j, "status"] <- "boundary"
      da_result[da_j, "note"] <- "the taxon's negative-binomial overdispersion estimate is zero: these counts show no overdispersion beyond Poisson, so theta is unbounded; the test used the cross-taxon trend, so its statistics stand"
    }
  } else {
    # "glm_nb" estimates theta per taxon inside MASS::glm.nb's alternating
    # fit, then Wald-tests the group coefficient at fixed scale 1, which is
    # summary.negbin's own default.
    da_warns <- character(0)
    da_fit <- tryCatch(
      withCallingHandlers(
        MASS::glm.nb(da_y ~ da_g + offset(da_offset), control = glm.control(maxit = 100)),
        warning = function(w) {
          da_warns <<- c(da_warns, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
      error = function(e) e)
    if (inherits(da_fit, "error")) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- paste("glm.nb stopped with an error:", conditionMessage(da_fit))
      next
    }
    da_warns <- unique(da_warns)
    if (!isTRUE(da_fit[["converged"]]) || !is.null(da_fit[["th.warn"]]) ||
        any(grepl("iteration limit|alternation limit|did not converge|NaNs produced", da_warns))) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- paste("the fit did not converge:",
                                       paste(c(da_fit[["th.warn"]], da_warns), collapse = "; "))
      next
    }
    da_co <- summary(da_fit, dispersion = 1)[["coefficients"]]
    if (!(da_term %in% rownames(da_co))) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- "the group coefficient is not estimable (aliased)"
      next
    }
    da_row <- da_co[da_term, ]
    if (!all(is.finite(da_row)) || da_row[[4]] < 0 || da_row[[4]] > 1) {
      da_result[da_j, "status"] <- "failed"
      da_result[da_j, "note"] <- "the fit returned a non-finite estimate, standard error or p-value"
      next
    }
    da_theta <- da_fit[["theta"]]
    da_result[da_j, c("estimate", "se", "statistic", "pvalue")] <- unname(da_row[1:4])
    da_result[da_j, "theta"] <- da_theta
    if (!is.finite(da_theta) || da_theta >= da_theta_upper) {
      da_result[da_j, "status"] <- "boundary"
      da_result[da_j, "note"] <- "the dispersion parameter theta reached its upper bound: these counts show no overdispersion, so the fit is effectively Poisson"
    } else if (da_theta <= da_theta_lower) {
      da_result[da_j, "status"] <- "boundary"
      da_result[da_j, "note"] <- "the dispersion parameter theta reached its lower bound: the variance is extreme relative to the mean"
    } else if (length(da_warns) > 0L) {
      da_result[da_j, "note"] <- paste("R warned:", paste(da_warns, collapse = "; "))
    }
  }
}
"""

"""
    _num(x) -> Union{Float64,Nothing}

A finite number as `Float64`, or `nothing` for R's NA, NaN or an infinity.
"""
_num(x) = (ismissing(x) || isnothing(x) || !isfinite(x)) ? nothing : Float64(x)

"""
    fit_nb(counts, groups, offset; levels, dispersion="glm_nb") -> DataFrame

Fit a negative-binomial GLM with a log link to each column of the samples x
taxa integer matrix `counts`. `offset` contains the natural logarithm of each
sample's size factor. `levels` is `(reference, contrast)`, so the estimate is
the natural-log fold change of `contrast` over `reference`.
`dispersion` names what the fits do and how they test: `"glm_nb"` (the
default) takes `MASS::glm.nb`'s maximum-likelihood theta per taxon and
Wald-tests the group coefficient at fixed scale 1; `"glmGamPoi"` fits one
`glmGamPoi::glm_gp` across all supplied taxa with overdispersion shrinkage
toward the cross-taxon trend and reports `glmGamPoi::test_de`'s
quasi-likelihood F-test of the group contrast — its `lfc` (log2 fold change)
and `lfc_se`, both converted to the natural-log scale so the columns carry one
effect scale. In that path `statistic` is the quasi-likelihood F, `pvalue`
its p-value, and `theta` the inverse of `glm_gp`'s negative-binomial
overdispersion for the taxon (its `overdispersions` element, the taxon's own
estimate before shrinkage), the same parameter `MASS::glm.nb`'s theta inverts;
it is `nothing` where that overdispersion is zero. The contrast is passed to
`test_de` as numeric weights, so condition labels are never parsed as R code.
Names are stripped and matched without regard to case.

Returns one row per taxon with `status` (`ok`, `boundary` or `failed`), `note`,
`estimate`, `se`, `statistic`, `pvalue` and `theta`; a failed taxon has
`nothing` for every statistic. Boundary fits retain their statistics: under
`"glm_nb"` theta at or above 1e7 marks the Poisson end and theta at or below
1e-8 marks extreme variance; under `"glmGamPoi"` a zero negative-binomial
overdispersion marks the Poisson boundary, and the row keeps its statistics,
since the F-test divides by the shrunken quasi-likelihood dispersion, which
stays defined there. Constant counts, complete separation and
unusable coefficients produce failed rows. Errors caught from the model-fitting
calls also produce failed rows; a caught `glm_gp` or `test_de` error fails every
taxon, with no fallback to `"glm_nb"`.

Throws `ArgumentError` for an unsupported dispersion name or mismatched
sample, group and offset lengths, `MASSUnavailable` when MASS cannot be loaded,
`GlmGamPoiUnavailable` when `"glmGamPoi"` is selected and its package cannot
be loaded, and `RBusyError` when the R runtime stays busy. R errors outside the
caught model-fitting calls propagate.
"""
function fit_nb(counts::AbstractMatrix{<:Integer}, groups::AbstractVector{<:AbstractString},
                offset::AbstractVector{<:Real}; levels::NTuple{2,String},
                dispersion::AbstractString="glm_nb")
    di = findfirst(s -> lowercase(s) == lowercase(strip(String(dispersion))), DISPERSIONS)
    di === nothing && throw(ArgumentError(
        "dispersion must be one of $(join(DISPERSIONS, ", ")), not '$dispersion'"))
    use_glp = DISPERSIONS[di] == "glmGamPoi"
    size(counts, 1) == length(groups) == length(offset) || throw(ArgumentError(
        "counts have $(size(counts, 1)) samples, groups $(length(groups)), offset $(length(offset))"))
    raw = with_r_lock(; timeout=R_WAIT_SECONDS[]) do
        RCall.rcopy(RCall.reval("requireNamespace('MASS', quietly = TRUE)")) || throw(MASSUnavailable())
        use_glp && !RCall.rcopy(RCall.reval("requireNamespace('glmGamPoi', quietly = TRUE)")) &&
            throw(GlmGamPoiUnavailable())
        RCall.globalEnv[:da_counts] = Matrix{Int}(counts)
        RCall.globalEnv[:da_group] = String.(groups)
        RCall.globalEnv[:da_levels] = collect(levels)
        RCall.globalEnv[:da_offset] = Float64.(offset)
        RCall.globalEnv[:da_theta_upper] = THETA_UPPER
        RCall.globalEnv[:da_theta_lower] = THETA_LOWER
        RCall.globalEnv[:da_use_glp] = use_glp
        try
            RCall.reval(_FIT_R)
            DataFrame(RCall.rcopy(RCall.reval("da_result")))
        finally
            RCall.reval("rm(list = intersect(ls(), c('da_counts', 'da_group', 'da_levels', " *
                        "'da_offset', 'da_theta_upper', 'da_theta_lower', 'da_use_glp', 'da_g', " *
                        "'da_term', 'da_n', 'da_result', 'da_design', 'da_contrast', 'da_glp', " *
                        "'da_glp_failed', 'da_gp', " *
                        "'da_j', 'da_y', 'da_absent', 'da_od', 'da_est', 'da_se', 'da_stat', " *
                        "'da_p', 'da_warns', 'da_fit', 'da_co', 'da_row', 'da_theta'))); invisible(gc())")
        end
    end
    DataFrame(status    = String.(raw.status),
              note      = String.(raw.note),
              estimate  = _num.(raw.estimate),
              se        = _num.(raw.se),
              statistic = _num.(raw.statistic),
              pvalue    = _num.(raw.pvalue),
              theta     = _num.(raw.theta))
end

"""
    clr_transform(x) -> Matrix{Float64}

Centred log-ratio of each row (sample) of the samples x taxa matrix `x`:
`log(x_ij)` minus the mean of `log(x_i·)`, so every row sums to zero. Every
value must be positive; replace zeros first.
"""
function clr_transform(x::AbstractMatrix{<:Real})
    all(v -> isfinite(v) && v > 0, x) || throw(ArgumentError(
        "the centred log-ratio needs positive finite values; replace zeros first"))
    l = log.(Float64.(x))
    l .- sum(l; dims=2) ./ size(l, 2)
end

# zCompositions::cmultRepl on the taxa that will be tested. z.warning = 1 turns
# off its own sparsity screen, and z.delete = FALSE stops it from dropping a
# row or column: either would silently change the taxa or misalign the samples
# with their groups. Which taxa are sparse enough to leave out is decided by
# `min_prevalence` before this runs. Errors and warnings are captured, not raised.
const _REPLACE_R = raw"""
da_warns <- character(0)
da_out <- tryCatch(
  withCallingHandlers(
    as.matrix(zCompositions::cmultRepl(da_counts, label = 0, method = "GBM", output = "prop",
                                       frac = da_frac, z.warning = 1, z.delete = FALSE,
                                       suppress.print = TRUE)),
    warning = function(w) {
      da_warns <<- c(da_warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
  error = function(e) conditionMessage(e))
"""

"""
    _check_compositions(out, zero_mask, samples) -> out

Check that cmultRepl's output `out` is one valid composition per sample: the
same shape as the input whose zeros `zero_mask` marks, and every row finite,
positive and summing to 1. Throws `ArgumentError` naming the first sample that
fails, pointing at `min_prevalence`.
"""
function _check_compositions(out::AbstractMatrix{<:Real}, zero_mask::AbstractMatrix{Bool},
                             samples::AbstractVector{<:AbstractString})
    size(out) == size(zero_mask) || error(
        "cmultRepl returned a $(size(out)) table for $(size(zero_mask)) input; a row or column was dropped")
    for i in axes(out, 1)
        row = view(out, i, :)
        if !all(v -> isfinite(v) && v > 0, row) || abs(sum(row) - 1) > 1e-8
            throw(ArgumentError(
                "zero replacement left sample '$(samples[i])' without a valid composition: " *
                "its $(count(view(zero_mask, i, :))) replaced zeros would take the whole sample. " *
                "Raise analysis.differential.min_prevalence so fewer rare taxa are tested"))
        end
    end
    out
end

"""
    replace_zeros(counts; frac=DEFAULT_DELTA, samples, taxa) -> NamedTuple

Replace the zeros of the samples x taxa read-count matrix `counts` with
`zCompositions::cmultRepl(counts, label = 0, method = "GBM", output = "prop",
frac = frac)`, the geometric Bayesian-multiplicative replacement for count
data. Returns `(proportions, zeros_replaced, imputed_mass, warnings)`:
`proportions` has the same shape as `counts`, each row summing to 1 with no
zero left; `imputed_mass` is the share of each sample's total held by replaced
values; `warnings` is whatever R warned.

The caller chooses the taxa: everything passed in is replaced and kept, none is
dropped. Throws `ArgumentError` when there are fewer than 2 taxa, when a taxon
has reads in fewer than 2 samples (the GBM prior is then undefined), when a
sample has no reads, or when cmultRepl refuses or returns a value that is not a
positive proportion; the messages name the taxon or sample and point at
`min_prevalence`. Throws `ZCompositionsUnavailable` when zCompositions cannot
be loaded and `RBusyError` when the R runtime stays busy.
"""
function replace_zeros(counts::AbstractMatrix{<:Real};
                       frac::Real=DEFAULT_DELTA,
                       samples::AbstractVector{<:AbstractString}=["sample $i" for i in axes(counts, 1)],
                       taxa::AbstractVector{<:AbstractString}=["taxon $j" for j in axes(counts, 2)])
    size(counts) == (length(samples), length(taxa)) || throw(ArgumentError(
        "the table is $(size(counts)) but there are $(length(samples)) samples and $(length(taxa)) taxa"))
    size(counts, 2) >= 2 || throw(ArgumentError(
        "the centred log-ratio needs at least 2 taxa; there are $(size(counts, 2))"))
    n = size(counts, 1)
    sparse = [j for j in axes(counts, 2) if count(>(0), view(counts, :, j)) < 2]
    isempty(sparse) || throw(ArgumentError(
        "$(length(sparse)) taxa have reads in fewer than 2 samples, so cmultRepl's " *
        "Bayesian-multiplicative prior cannot be estimated for them (" *
        join(("'$(taxa[j])'" for j in first(sparse, 5)), ", ") *
        (length(sparse) > 5 ? ", ..." : "") * "); raise analysis.differential.min_prevalence " *
        "to at least $(round(2 / n; digits=3)) so that only taxa seen in 2 or more samples are tested"))
    for i in axes(counts, 1)
        sum(view(counts, i, :)) > 0 || throw(ArgumentError(
            "sample '$(samples[i])' has no reads in the $(size(counts, 2)) taxa that pass " *
            "min_prevalence, so it has no composition to transform"))
    end

    zero_mask = counts .== 0
    n_zero = count(zero_mask)
    out, warns = with_r_lock(; timeout=R_WAIT_SECONDS[]) do
        RCall.rcopy(RCall.reval("requireNamespace('zCompositions', quietly = TRUE)")) ||
            throw(ZCompositionsUnavailable())
        # cmultRepl stops when there is no zero to replace; the closure of the
        # data is then the whole answer.
        n_zero == 0 && return (Float64.(counts) ./ sum(counts; dims=2), String[])
        RCall.globalEnv[:da_counts] = Matrix{Float64}(counts)
        RCall.globalEnv[:da_frac] = Float64(frac)
        try
            RCall.reval(_REPLACE_R)
            res = RCall.rcopy(RCall.reval("da_out"))
            res isa AbstractString && throw(ArgumentError(
                "zCompositions::cmultRepl refused the table: $res. Raising " *
                "analysis.differential.min_prevalence leaves fewer, better-observed taxa"))
            (Matrix{Float64}(res), String.(RCall.rcopy(Vector{String}, RCall.reval("da_warns"))))
        finally
            RCall.reval("rm(list = intersect(ls(), c('da_counts', 'da_frac', 'da_out', 'da_warns'))); " *
                        "invisible(gc())")
        end
    end
    _check_compositions(out, zero_mask, samples)
    mass = [sum(out[i, j] for j in axes(out, 2) if zero_mask[i, j]; init=0.0) for i in axes(out, 1)]
    (proportions=out, zeros_replaced=n_zero, imputed_mass=mass, warnings=unique(warns))
end

# The per-taxon Welch t-test loop, with the same `da_` naming and statuses as
# `_FIT_R` but no `boundary`: a t-test has no dispersion parameter to run to a bound.
const _FIT_WELCH_R = raw"""
da_g <- factor(da_group, levels = da_levels)
da_n <- ncol(da_values)
da_result <- data.frame(status = rep("ok", da_n), note = rep("", da_n),
                        estimate = rep(NA_real_, da_n), se = rep(NA_real_, da_n),
                        statistic = rep(NA_real_, da_n), pvalue = rep(NA_real_, da_n),
                        stringsAsFactors = FALSE)
for (da_j in seq_len(da_n)) {
  da_y <- da_values[, da_j]
  if (length(unique(da_y)) < 2L) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- "the values are constant across samples: there is nothing to estimate"
    next
  }
  da_warns <- character(0)
  da_tt <- tryCatch(
    withCallingHandlers(
      stats::t.test(da_y[da_g == da_levels[2]], da_y[da_g == da_levels[1]], var.equal = FALSE),
      warning = function(w) {
        da_warns <<- c(da_warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  if (inherits(da_tt, "error")) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- paste("t.test stopped with an error:", conditionMessage(da_tt))
    next
  }
  da_row <- c(unname(da_tt[["estimate"]][1] - da_tt[["estimate"]][2]), unname(da_tt[["stderr"]]),
              unname(da_tt[["statistic"]]), da_tt[["p.value"]])
  if (!all(is.finite(da_row)) || da_row[[2]] <= 0 || da_row[[4]] < 0 || da_row[[4]] > 1) {
    da_result[da_j, "status"] <- "failed"
    da_result[da_j, "note"] <- paste(c("the test returned a non-finite or zero standard error, so there is no test (both groups have zero variance)",
                                       unique(da_warns)), collapse = "; ")
    next
  }
  da_result[da_j, c("estimate", "se", "statistic", "pvalue")] <- da_row
  if (length(da_warns) > 0L) {
    da_result[da_j, "note"] <- paste("R warned:", paste(unique(da_warns), collapse = "; "))
  }
}
"""

"""
    fit_welch(values, groups; levels) -> DataFrame

Welch's two-sample t-test, `stats::t.test(contrast, reference, var.equal =
FALSE)`, on each column of the samples x taxa matrix `values` (for `clr_welch`,
centred log-ratios). `levels` is `(reference, contrast)`, so the estimate is
the mean of `contrast` minus the mean of `reference`; the variances of the two
groups are not assumed equal, since the groups often differ in size. Returns
one row per taxon with `status` (`ok` or `failed`), `note`, `estimate`, `se`,
`statistic` (Welch's t) and `pvalue`; a failed taxon has `nothing` for every
statistic. Throws `RBusyError` when the R runtime stays busy.
"""
function fit_welch(values::AbstractMatrix{<:Real}, groups::AbstractVector{<:AbstractString};
                   levels::NTuple{2,String})
    size(values, 1) == length(groups) || throw(ArgumentError(
        "values have $(size(values, 1)) samples and groups $(length(groups))"))
    raw = with_r_lock(; timeout=R_WAIT_SECONDS[]) do
        RCall.globalEnv[:da_values] = Matrix{Float64}(values)
        RCall.globalEnv[:da_group] = String.(groups)
        RCall.globalEnv[:da_levels] = collect(levels)
        try
            RCall.reval(_FIT_WELCH_R)
            DataFrame(RCall.rcopy(RCall.reval("da_result")))
        finally
            RCall.reval("rm(list = intersect(ls(), c('da_values', 'da_group', 'da_levels', " *
                        "'da_g', 'da_n', 'da_result', 'da_j', 'da_y', 'da_warns', 'da_tt', " *
                        "'da_row'))); invisible(gc())")
        end
    end
    DataFrame(status    = String.(raw.status),
              note      = String.(raw.note),
              estimate  = _num.(raw.estimate),
              se        = _num.(raw.se),
              statistic = _num.(raw.statistic),
              pvalue    = _num.(raw.pvalue))
end

# One MGLM fit of the whole composition, with the same `da_` naming as `_FIT_R`.
# The reference taxon is the last column, which is MGLM's own baseline for
# "MN"; for "DM" every taxon has its own coefficients, and the reference enters
# through the contrast below. MGLMreg.fit sets options(warn = -1) while it
# iterates and restores it only on a normal return, so the caller's setting is
# restored here whatever happens. Any error, a fit that reaches the iteration
# cap, a warning that the fit did not converge or is not at a maximum, and an
# information matrix that is not positive definite each refuse the whole fit:
# there is no fallback to another model.
#
# For taxon j the group coefficient's index in MGLM's coefficient vector is
# (j - 1) * 2 + 2, column-major over a 2 x taxa matrix. Under "MN" that
# coefficient is itself the change in log(p_j / p_reference). Under "DM"
# log(alpha_j / alpha_reference) has the same meaning, so the estimate is the
# difference of the two group coefficients and its variance takes their
# covariance from the inverse of the observed information.
#
# A multinomial of two taxa is a binomial: the same likelihood, and its logit is
# the log ratio of the first taxon to the reference. MGLM 0.2.3 cannot fit it
# ("non-conformable arrays": its one-column response matrix is dropped to a
# vector), so it is fitted as the binomial GLM it is, whose observed and
# expected information coincide under the canonical link.
const _FIT_MGLM_R = raw"""
da_g <- factor(da_group, levels = da_levels)
da_X <- model.matrix(~ da_g)
da_warns <- character(0)
da_binomial <- da_dist == "MN" && ncol(da_counts) == 2
da_ow <- options(warn = 0)
da_fit <- tryCatch(
  withCallingHandlers(
    if (da_binomial) {
      stats::glm(da_counts ~ da_g, family = stats::binomial(),
                 control = stats::glm.control(maxit = da_maxiters))
    } else {
      MGLM::MGLMreg.fit(Y = da_counts, X = da_X, dist = da_dist, maxiters = da_maxiters)
    },
    warning = function(w) {
      da_warns <<- c(da_warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
  error = function(e) e)
options(da_ow)
# MGLM's own minorisation steps fit binomial and Poisson GLMs to non-integer
# working responses, and dbinom warns once per value ("non-integer x =
# 2.18..."). The value is dropped so that each kind of warning is listed once.
da_warns <- unique(sub("= [-+0-9.eE]+$", "= ...", trimws(da_warns)))
da_k <- ncol(da_counts)
da_out <- list(reason = "", warnings = da_warns, iterations = NA_real_,
               loglik = NA_real_, estimate = rep(NA_real_, da_k - 1),
               se = rep(NA_real_, da_k - 1), statistic = rep(NA_real_, da_k - 1),
               pvalue = rep(NA_real_, da_k - 1), alpha0 = rep(NA_real_, 2),
               theta = rep(NA_real_, 2))
da_fatal <- grepl("converge|saddle|singular|Out of range|diverge|removed", da_warns)
# Each group's total concentration, kept even when the fit is refused: a
# concentration that ran off to infinity explains a refusal at the boundary.
if (da_dist == "DM" && !inherits(da_fit, "error")) {
  da_B <- da_fit@coefficients
  da_out$alpha0 <- c(sum(exp(da_B[1, ])), sum(exp(da_B[1, ] + da_B[2, ])))
  # Computed here so that an infinite concentration gives theta = 0.
  da_out$theta <- 1 / (1 + da_out$alpha0)
}
if (inherits(da_fit, "error")) {
  da_out$reason <- paste(if (da_binomial) "the binomial fit" else "MGLMreg.fit",
                         "stopped with an error:", conditionMessage(da_fit))
} else if (da_binomial) {
  if (!da_fit$converged || da_fit$iter >= da_maxiters) {
    da_out$reason <- paste("the fit did not converge within", da_maxiters, "iterations")
  } else if (any(da_fatal)) {
    da_out$reason <- paste("the fit is not a usable maximum:", paste(da_warns[da_fatal], collapse = "; "))
  } else {
    da_out$iterations <- da_fit$iter
    da_out$loglik <- as.numeric(stats::logLik(da_fit))
    da_out$estimate <- unname(stats::coef(da_fit)[2])
    da_out$se <- sqrt(unname(stats::vcov(da_fit)[2, 2]))
    da_out$statistic <- da_out$estimate / da_out$se
    da_out$pvalue <- 2 * pnorm(-abs(da_out$statistic))
  }
} else if (da_fit@iter >= da_maxiters) {
  da_out$reason <- paste("the fit did not converge within", da_maxiters, "iterations")
} else if (any(da_fatal)) {
  da_out$reason <- paste("the fit is not a usable maximum:", paste(da_warns[da_fatal], collapse = "; "))
} else {
  da_out$iterations <- da_fit@iter
  da_out$loglik <- da_fit@logL
  da_B <- da_fit@coefficients
  da_V <- tryCatch(chol2inv(chol(-da_fit@Hessian)), error = function(e) NULL)
  if (is.null(da_V)) {
    da_out$reason <- "the observed information is not positive definite, so there are no standard errors"
  } else {
    for (da_j in seq_len(da_k - 1)) {
      da_a <- (da_j - 1) * 2 + 2
      if (da_dist == "MN") {
        da_est <- da_B[2, da_j]
        da_var <- da_V[da_a, da_a]
      } else {
        da_r <- (da_k - 1) * 2 + 2
        da_est <- da_B[2, da_j] - da_B[2, da_k]
        da_var <- da_V[da_a, da_a] + da_V[da_r, da_r] - 2 * da_V[da_a, da_r]
      }
      da_out$estimate[da_j] <- da_est
      da_out$se[da_j] <- sqrt(da_var)
    }
    da_out$statistic <- da_out$estimate / da_out$se
    da_out$pvalue <- 2 * pnorm(-abs(da_out$statistic))
  }
}
"""

"""
    fit_mglm(counts, groups; levels, dist) -> NamedTuple

Fit one MGLM regression of the samples x taxa integer matrix `counts` on the
two-level factor `groups`, with `levels = (reference, contrast)`. `dist` is
`"MN"` (multinomial logit) or `"DM"` (Dirichlet-multinomial, a log link on
every taxon's Dirichlet parameter). The last column is the reference taxon.
A multinomial of two taxa is the binomial logistic regression it equals, fitted
by `stats::glm`, because MGLM cannot fit a one-column multinomial response.

Returns `reason` (empty when the fit is usable, otherwise why it was refused),
`warnings` (every distinct warning MGLM raised), `iterations`, `loglik`, and
for each taxon but the reference, in column order: `estimate` (the change in
the natural log of the taxon's ratio to the reference, contrast over
reference), `se`, `statistic` (Wald z) and `pvalue` (two-sided), each `nothing`
when not finite. For `"DM"`, `alpha0` holds each group's total Dirichlet
concentration and `theta` each `1 / (1 + alpha0)`, reference first, so an
infinite concentration has `alpha0 = nothing` and `theta = 0`; otherwise all
four are `nothing`. Throws
`MGLMUnavailable` when MGLM cannot be loaded and `RBusyError` when the R runtime
stays busy.
"""
function fit_mglm(counts::AbstractMatrix{<:Integer}, groups::AbstractVector{<:AbstractString};
                  levels::NTuple{2,String}, dist::AbstractString)
    dist in ("MN", "DM") || throw(ArgumentError("dist must be MN or DM, not '$dist'"))
    size(counts, 1) == length(groups) || throw(ArgumentError(
        "counts have $(size(counts, 1)) samples and groups $(length(groups))"))
    size(counts, 2) >= 2 || throw(ArgumentError(
        "a compositional model needs at least 2 taxa; there are $(size(counts, 2))"))
    raw = with_r_lock(; timeout=R_WAIT_SECONDS[]) do
        RCall.rcopy(RCall.reval("requireNamespace('MGLM', quietly = TRUE)")) ||
            throw(MGLMUnavailable())
        RCall.globalEnv[:da_counts] = Matrix{Float64}(counts)
        RCall.globalEnv[:da_group] = String.(groups)
        RCall.globalEnv[:da_levels] = collect(levels)
        RCall.globalEnv[:da_dist] = String(dist)
        RCall.globalEnv[:da_maxiters] = MGLM_MAXITERS
        try
            RCall.reval(_FIT_MGLM_R)
            RCall.rcopy(Dict{Symbol,Any}, RCall.reval("da_out"))
        finally
            RCall.reval("rm(list = intersect(ls(), c('da_counts', 'da_group', 'da_levels', " *
                        "'da_dist', 'da_maxiters', 'da_g', 'da_X', 'da_warns', 'da_ow', " *
                        "'da_fit', 'da_k', 'da_out', 'da_fatal', 'da_B', 'da_V', 'da_j', 'da_binomial', " *
                        "'da_a', 'da_r', 'da_est', 'da_var'))); invisible(gc())")
        end
    end
    vec_num(x) = _num.(x isa AbstractVector ? x : [x])
    warns = raw[:warnings]
    (reason     = String(raw[:reason]),
     warnings   = warns isa AbstractString ? [String(warns)] : String.(collect(warns)),
     iterations = _num(raw[:iterations]),
     loglik     = _num(raw[:loglik]),
     estimate   = vec_num(raw[:estimate]),
     se         = vec_num(raw[:se]),
     statistic  = vec_num(raw[:statistic]),
     pvalue     = vec_num(raw[:pvalue]),
     alpha0     = vec_num(raw[:alpha0]),
     theta      = vec_num(raw[:theta]))
end

"""
    fit_multinomial(counts, groups; levels) -> NamedTuple

The multinomial logit regression of the samples x taxa integer matrix `counts`
on the two-level factor `groups` (`levels = (reference, contrast)`), with the
last column as the reference taxon, in closed form.

With one indicator for the contrast group, the model gives each group its own
composition, and the maximum-likelihood composition of a group is the pooled
proportions of its samples. For taxon `j` and reference `r`, with pooled counts
`a` in the reference group and `b` in the contrast group, the estimate is
`log(b_j / b_r) - log(a_j / a_r)` and the inverse of the observed information
gives the variance `1/a_j + 1/a_r + 1/b_j + 1/b_r`. Every pooled count must be
positive: otherwise the log ratio has no finite maximum (complete separation).
There is nothing to iterate, so a fit cannot fail to converge. `fit_mglm(...;
dist = "MN")` computes the same model numerically; the tests hold the two to
each other.

Pearson's statistic compares each sample's counts to its group's fitted
composition on `(n - 2) * (taxa - 1)` degrees of freedom. `dispersion` holds it,
its ratio to those degrees of freedom (about 1 when sampling alone explains the
variation) and its upper-tail chi-squared p-value, which are `nothing` with no
residual degrees of freedom.

Returns the fields of `fit_mglm` (`iterations = 0`, no `warnings`, `alpha0` and
`theta` all `nothing`) and `dispersion`. Throws `ArgumentError` for unusable
input and `RBusyError` when the R runtime, which supplies the normal and
chi-squared tails and the log-likelihood, stays busy.
"""
function fit_multinomial(counts::AbstractMatrix{<:Integer}, groups::AbstractVector{<:AbstractString};
                         levels::NTuple{2,String})
    n, k = size(counts)
    n == length(groups) || throw(ArgumentError("counts have $n samples and groups $(length(groups))"))
    k >= 2 || throw(ArgumentError("a compositional model needs at least 2 taxa; there are $k"))
    all(g -> g in levels, groups) || throw(ArgumentError("every sample must belong to $(levels[1]) or $(levels[2])"))
    all(>=(0), counts) || throw(ArgumentError("counts must be non-negative"))
    inA = groups .== levels[1]
    inB = groups .== levels[2]
    (any(inA) && any(inB)) || throw(ArgumentError("each group needs at least one sample"))
    a = vec(sum(counts[inA, :]; dims=1))
    b = vec(sum(counts[inB, :]; dims=1))
    (all(>(0), a) && all(>(0), b)) || throw(ArgumentError(
        "every taxon needs reads in both groups (complete separation has no finite estimate)"))
    m = vec(sum(counts; dims=2))
    all(>(0), m) || throw(ArgumentError("every sample needs reads in the composition"))
    r = k
    estimate = [(log(b[j]) - log(b[r])) - (log(a[j]) - log(a[r])) for j in 1:k-1]
    se = [sqrt(1 / a[j] + 1 / a[r] + 1 / b[j] + 1 / b[r]) for j in 1:k-1]
    statistic = estimate ./ se
    pA = a ./ sum(a)
    pB = b ./ sum(b)
    chi2 = 0.0
    for i in 1:n, j in 1:k
        e = m[i] * (inA[i] ? pA[j] : pB[j])
        chi2 += (counts[i, j] - e)^2 / e
    end
    df = (n - 2) * (k - 1)
    raw = with_r_lock(; timeout=R_WAIT_SECONDS[]) do
        RCall.globalEnv[:da_z] = statistic
        RCall.globalEnv[:da_y] = Matrix{Float64}(counts)
        RCall.globalEnv[:da_p] = permutedims(hcat(pA, pB)[:, ifelse.(inA, 1, 2)])
        RCall.globalEnv[:da_chi2] = chi2
        RCall.globalEnv[:da_df] = df
        try
            RCall.rcopy(Dict{Symbol,Any}, RCall.reval("""
                list(pvalue = 2 * pnorm(-abs(da_z)),
                     loglik = sum(vapply(seq_len(nrow(da_y)), function(i)
                         dmultinom(da_y[i, ], prob = da_p[i, ], log = TRUE), numeric(1))),
                     dispersion_p = if (da_df > 0) pchisq(da_chi2, da_df, lower.tail = FALSE) else NA_real_)
                """))
        finally
            RCall.reval("rm(list = intersect(ls(), c('da_z', 'da_y', 'da_p', 'da_chi2', 'da_df')))")
        end
    end
    pv = raw[:pvalue]
    (reason     = "",
     warnings   = String[],
     iterations = 0.0,
     loglik     = _num(raw[:loglik]),
     estimate   = _num.(estimate),
     se         = _num.(se),
     statistic  = _num.(statistic),
     pvalue     = _num.(pv isa AbstractVector ? pv : [pv]),
     alpha0     = [nothing, nothing],
     theta      = [nothing, nothing],
     dispersion = (pearson_chi2 = chi2, df = df,
                   ratio = df > 0 ? chi2 / df : nothing,
                   pvalue = df > 0 ? _num(raw[:dispersion_p]) : nothing))
end

"""
    _row(taxon, prevalence, note) -> Dict{String,Any}

A results row with no statistics, as for a taxon that was not fitted.
"""
_row(taxon, prevalence, note) = Dict{String,Any}(
    "taxon" => String(taxon), "status" => "filtered", "note" => note,
    "estimate" => nothing, "log2_fold_change" => nothing,
    "standard_error" => nothing, "statistic" => nothing,
    "pvalue" => nothing, "padj" => nothing, "dispersion_theta" => nothing,
    "prevalence" => prevalence)

"""
    differential_abundance(counts, samples, taxa, groups; reference, contrast,
                           config=DifferentialConfig()) -> Dict{String,Any}

Test every taxon (column) of the samples x taxa read-count matrix for a
difference in abundance between the samples labelled `contrast` and those
labelled `reference` in `groups`, by `config.method`.

`nb_glm`: size factors are computed on the full matrix by `config.offset` and
enter each negative-binomial model as `log(factor)`; the estimate is a
natural-log fold change. `config.dispersion` selects the fits and the test:
`"glm_nb"` (per-taxon `MASS::glm.nb` with its maximum-likelihood theta) or
`"glmGamPoi"` (one `glmGamPoi::glm_gp` fit across the taxa passing the
prevalence filter, with overdispersion shrinkage, and `glmGamPoi::test_de`'s
quasi-likelihood F-test of the group contrast). The result's `config`
includes the selected dispersion name.

`clr_welch`, in this order: (1) `min_prevalence` chooses the taxa, and taxa with
no reads in any sample are always left out; (2) the zeros of those taxa only
are replaced by `zCompositions::cmultRepl` (GBM, `frac =
config.replacement_delta`), so the rare taxa that are not tested contribute no
imputed values; (3) each sample is transformed to centred log-ratios over the
same taxa; (4) each taxon is tested by Welch's t-test. Replacing zeros across
every observed taxon first would let imputed values for rare taxa take over
the samples of a sparse table. The estimate is the difference in mean CLR,
contrast minus reference: a difference in centred-log-ratio units, not a fold
change, relative to the geometric mean of the tested taxa. Replaced zeros are
not measurements; `diagnostics.zero_replacement` reports their share of each
sample. Each group needs at least 2 samples.

`multinomial` and `dirichlet_multinomial` fit one model of the composition of
the taxa that pass `min_prevalence` and have reads in both groups, conditioned
on each sample's read total: `multinomial` in closed form (`fit_multinomial`),
`dirichlet_multinomial` with `MGLM::MGLMreg.fit`. A taxon with no reads in every
sample of one group (complete separation) is `failed` with its reason and left
out of the composition. The reference taxon is `config.mn_reference_taxon`, or
the fitted taxon with the most reads; its row has status `reference` and no
statistics. Every other estimate is the change in the natural log of the
taxon's ratio to the reference, contrast over reference, with a Wald z-test.
`dirichlet_multinomial` needs at least 2 samples in each group and reports each
group's total concentration `alpha0` and `theta = 1 / (1 + alpha0)` in
`diagnostics.overdispersion`; when a group shows no overdispersion (excess
variance below `DM_EXCESS_FLOOR` at its mean read total) the fitted rows are
`boundary`, keeping their statistics. `multinomial` reports Pearson's
goodness-of-fit test in `diagnostics.multinomial`; when its p-value is below
`MN_DISPERSION_ALPHA` the counts are overdispersed, and every tested row keeps
its statistics with a note that its standard error is too small and by about
how much. At most `MAX_COMPOSITIONAL_TAXA` taxa enter a
fit. A Dirichlet-multinomial fit that errors, reaches MGLM's iteration cap, warns that it did not
converge or is not at a maximum, or has an information matrix that is not
positive definite fails every taxon with that reason.

For every method, samples with no reads are left out before anything else and
named in `diagnostics.samples_without_reads`; they have no library size and no
composition. Taxa present in fewer than `config.min_prevalence` of the
samples are reported as `filtered` and not fitted, and the Benjamini-Hochberg
family is the fitted taxa that produced a p-value; failed, filtered and
reference taxa carry `padj = nothing`. The result's `effect` names the row key
that holds the effect size and its label.

Throws `ArgumentError` for unusable input (including a zero replacement that
cannot be made, an unknown or unfitted reference taxon, and too many taxa for a
compositional fit), `ScalingRefusal` when the offset cannot be computed,
`MASSUnavailable`, `GlmGamPoiUnavailable`, `ZCompositionsUnavailable` or
`MGLMUnavailable` (Dirichlet-multinomial only) when a required R package is missing, `RBusyError` when the R
runtime stays busy, and an `ErrorException` when no taxon could be fitted at
all, including when the `glm_gp` or MGLM fit fails. Uncaught R errors from the
fitting and zero-replacement helpers propagate.
"""
function differential_abundance(counts::AbstractMatrix{<:Real},
                                samples::AbstractVector{<:AbstractString},
                                taxa::AbstractVector{<:AbstractString},
                                groups::AbstractVector{<:AbstractString};
                                reference::AbstractString, contrast::AbstractString,
                                config::DifferentialConfig=DifferentialConfig())
    reference == contrast && throw(ArgumentError(
        "the two groups must differ, but both are '$reference'"))
    length(groups) == length(samples) || throw(ArgumentError(
        "$(length(groups)) group labels for $(length(samples)) samples"))
    isempty(taxa) && throw(ArgumentError("there are no taxa to test"))
    validate_counts(counts, samples, taxa)
    unknown = setdiff(unique(groups), (reference, contrast))
    isempty(unknown) || throw(ArgumentError(
        "samples belong to groups other than '$reference' and '$contrast': $(join(unknown, ", "))"))
    # A sample with no reads (a blank emptied by primer trimming, say) has no
    # library size and no composition, so neither method can use it. It is left
    # out, and named in `diagnostics.samples_without_reads`, rather than letting
    # one empty sample refuse the whole analysis.
    has_reads = [sum(view(counts, i, :)) > 0 for i in axes(counts, 1)]
    without_reads = String.(samples[.!has_reads])
    if !isempty(without_reads)
        counts, samples, groups = counts[has_reads, :], samples[has_reads], groups[has_reads]
    end
    n_ref = count(==(reference), groups)
    n_con = count(==(contrast), groups)
    dropped_note = isempty(without_reads) ? "" :
        " after leaving out $(length(without_reads)) sample(s) with no reads ($(join(without_reads, ", ")))"
    (n_ref >= 1 && n_con >= 1) || throw(ArgumentError(
        "each group needs at least one sample; '$reference' has $n_ref and '$contrast' has $n_con$dropped_note"))
    n_ref + n_con >= 3 || throw(ArgumentError(
        "a group effect and a variance cannot be estimated from $(n_ref + n_con) samples; at least 3 are needed$dropped_note"))

    n = length(samples)
    present = [count(>(0), view(counts, :, j)) for j in axes(counts, 2)]
    prevalence = present ./ n
    rows = [_row(taxa[j], prevalence[j],
                 "present in $(present[j]) of $n samples, below " *
                 "analysis.differential.min_prevalence = $(config.min_prevalence)")
            for j in axes(counts, 2)]
    levels = (String(reference), String(contrast))
    diagnostics = Dict{String,Any}("samples_without_reads" => without_reads)

    if config.method == "nb_glm"
        factors = size_factors(counts, samples, config.offset)
        tested = findall(>=(config.min_prevalence), prevalence)
        if config.dispersion == "glmGamPoi"
            # glmGamPoi fits every taxon together: an all-zero taxon has a
            # dispersion of exactly 0 and a quasi-likelihood dispersion of
            # exactly 1, and both feed the trend and the shrinkage prior that
            # every other taxon is tested against. Leave such taxa out of the
            # shared fit (glm_nb fits each alone and reports them as constant).
            for j in tested
                present[j] == 0 && (rows[j]["note"] =
                    "no reads in any sample of either group, so it is not part of the shared glmGamPoi fit")
            end
            tested = filter(j -> present[j] > 0, tested)
        end
        fits = isempty(tested) ? nothing :
            fit_nb(Int.(counts[:, tested]), groups, log.(factors); levels,
                   dispersion=config.dispersion)
        if !isnothing(fits)
            for (k, j) in enumerate(tested)
                f = fits[k, :]
                merge!(rows[j], Dict{String,Any}(
                    "status" => f.status, "note" => f.note, "estimate" => f.estimate,
                    "log2_fold_change" => isnothing(f.estimate) ? nothing : f.estimate / log(2),
                    "standard_error" => f.se, "statistic" => f.statistic,
                    "pvalue" => f.pvalue, "dispersion_theta" => f.theta))
            end
        end
        nb_fit = config.dispersion == "glm_nb" ? "MASS::glm.nb" : "glmGamPoi::glm_gp"
        if config.dispersion == "glm_nb"
            method_text = "Negative-binomial GLM per taxon ($nb_fit, log link) with a " *
                          "$(uppercase(config.offset)) size-factor offset; Wald test of the group " *
                          "coefficient; Benjamini-Hochberg adjustment over the fitted taxa"
        else
            method_text = "Negative-binomial GLM per taxon ($nb_fit, log link) with a " *
                          "$(uppercase(config.offset)) size-factor offset; quasi-likelihood F-test " *
                          "of the group contrast (glmGamPoi::test_de) with overdispersion shrinkage; " *
                          "Benjamini-Hochberg adjustment over the fitted taxa"
        end
        effect = Dict("key" => "log2_fold_change", "label" => "log2 fold change")
        size_factor_rows = [Dict("sample" => String(samples[i]), "group" => String(groups[i]),
                                 "factor" => factors[i]) for i in eachindex(samples)]
        config_echo = Dict{String,Any}("method" => config.method, "offset" => config.offset,
                                       "min_prevalence" => config.min_prevalence,
                                       "dispersion" => config.dispersion)
    elseif config.method == "clr_welch"
        (n_ref >= 2 && n_con >= 2) || throw(ArgumentError(
            "Welch's t-test needs at least 2 samples in each group to estimate its variance; " *
            "'$reference' has $n_ref and '$contrast' has $n_con$dropped_note"))
        for j in findall(==(0), present)
            rows[j]["note"] = "no reads in any sample of either group, so it is not part of the composition"
        end
        tested = findall(j -> present[j] > 0 && prevalence[j] >= config.min_prevalence, axes(counts, 2))
        length(tested) >= 2 || throw(ArgumentError(
            "the centred log-ratio needs at least 2 taxa with reads at or above " *
            "analysis.differential.min_prevalence = $(config.min_prevalence); there are $(length(tested))"))
        replaced = replace_zeros(counts[:, tested]; frac=config.replacement_delta,
                                 samples, taxa=taxa[tested])
        clr = clr_transform(replaced.proportions)
        fits = fit_welch(clr, groups; levels)
        for (k, j) in enumerate(tested)
            f = fits[k, :]
            merge!(rows[j], Dict{String,Any}(
                "status" => f.status, "note" => f.note, "estimate" => f.estimate,
                "standard_error" => f.se, "statistic" => f.statistic,
                "pvalue" => f.pvalue))
        end
        method_text = "Welch's two-sample t-test per taxon (stats::t.test, var.equal = FALSE) on " *
                      "centred log-ratios over the taxa passing min_prevalence, after their zeros " *
                      "were replaced by zCompositions::cmultRepl (GBM, frac = $(config.replacement_delta)); " *
                      "Benjamini-Hochberg adjustment over the fitted taxa. Estimates are " *
                      "differences in CLR units, not fold changes, and replaced zeros are not measurements"
        effect = Dict("key" => "estimate", "label" => "CLR difference")
        size_factor_rows = Dict{String,Any}[]
        config_echo = Dict{String,Any}("method" => config.method,
                                       "min_prevalence" => config.min_prevalence,
                                       "replacement_delta" => config.replacement_delta)
        sorted_mass = sort(replaced.imputed_mass)
        diagnostics["zero_replacement"] = Dict{String,Any}(
            "method" => "zCompositions::cmultRepl (GBM)",
            "delta" => config.replacement_delta, "zeros_replaced" => replaced.zeros_replaced,
            "n_taxa_in_composition" => length(tested),
            "n_taxa_unobserved" => count(==(0), present),
            "median_imputed_fraction" => _median(sorted_mass),
            "max_imputed_fraction" => last(sorted_mass),
            "warnings" => replaced.warnings)
    else
        dm = config.method == "dirichlet_multinomial"
        dm && !(n_ref >= 2 && n_con >= 2) && throw(ArgumentError(
            "the Dirichlet-multinomial model estimates each group's overdispersion from the " *
            "variation between its samples, so it needs at least 2 samples in each group; " *
            "'$reference' has $n_ref and '$contrast' has $n_con$dropped_note"))
        for j in findall(==(0), present)
            rows[j]["note"] = "no reads in any sample of either group, so it is not part of the composition"
        end
        candidates = findall(j -> present[j] > 0 && prevalence[j] >= config.min_prevalence, axes(counts, 2))
        # Complete separation: a taxon with no reads in every sample of one group
        # has an unbounded log ratio there, so it has no maximum-likelihood
        # estimate. It is refused with its reason and left out of the
        # composition the model fits, rather than being given a diverged value.
        separated = Dict{Int,String}()
        for j in candidates
            g = findfirst(l -> all(i -> groups[i] != l || counts[i, j] == 0, eachindex(groups)), levels)
            isnothing(g) || (separated[j] = levels[g])
        end
        for (j, lvl) in separated
            rows[j]["status"] = "failed"
            rows[j]["note"] = "no reads in any '$lvl' sample (complete separation): its log ratio " *
                              "is unbounded and the Wald test is undefined, so it is left out of " *
                              "the composition and no p-value is reported"
        end
        tested = filter(j -> !haskey(separated, j), candidates)
        length(tested) >= 2 || throw(ArgumentError(
            "a compositional model needs at least 2 taxa with reads in both groups at or above " *
            "analysis.differential.min_prevalence = $(config.min_prevalence); there are $(length(tested))"))
        length(tested) <= MAX_COMPOSITIONAL_TAXA || throw(ArgumentError(
            "$(length(tested)) taxa would enter one compositional fit, above the limit of " *
            "$MAX_COMPOSITIONAL_TAXA; raise analysis.differential.min_prevalence or choose a " *
            "coarser rank"))
        totals = [sum(view(counts, :, j)) for j in axes(counts, 2)]
        ref = if isnothing(config.mn_reference_taxon)
            tested[argmax(totals[tested])]
        else
            k = findfirst(==(config.mn_reference_taxon), taxa)
            isnothing(k) && throw(ArgumentError(
                "analysis.differential.mn_reference_taxon is '$(config.mn_reference_taxon)', " *
                "which is not a taxon of this table"))
            k in tested || throw(ArgumentError(
                "analysis.differential.mn_reference_taxon '$(config.mn_reference_taxon)' is not " *
                "fitted (" * (haskey(separated, k) ? "it has no reads in any '$(separated[k])' sample" :
                              present[k] == 0 ? "it has no reads" :
                              "it is below min_prevalence") *
                "), so it cannot anchor the log ratios; choose a taxon with reads in both groups"))
            k
        end
        order = [filter(!=(ref), tested); ref]
        sub = Int.(counts[:, order])
        for i in axes(sub, 1)
            sum(view(sub, i, :)) > 0 || throw(ArgumentError(
                "sample '$(samples[i])' has no reads in the $(length(order)) taxa the " *
                "compositional model fits, so it has no composition; lower " *
                "analysis.differential.min_prevalence or leave the sample out"))
        end
        dist = dm ? "DM" : "MN"
        fit = dm ? fit_mglm(sub, groups; levels, dist) : fit_multinomial(sub, groups; levels)
        # A group whose counts show no overdispersion: see DM_EXCESS_FLOOR.
        theta = fit.theta
        flat = String[]
        if dm
            for g in 1:2
                m = [sum(view(sub, i, :)) for i in axes(sub, 1) if groups[i] == levels[g]]
                !isnothing(theta[g]) && (sum(m) / length(m) - 1) * theta[g] < DM_EXCESS_FLOOR &&
                    push!(flat, levels[g])
            end
        end
        # Only when both groups are flat is the multinomial the same fit; with one
        # overdispersed group it would understate that group's variance.
        both_flat = length(flat) == 2
        flat_text = "no overdispersion beyond multinomial sampling in " *
                    join(("'$l'" for l in flat), " and ") * ", so the Dirichlet concentration " *
                    "there has no finite estimate"
        other = both_flat || isempty(flat) ? "" : only(filter(!=(only(flat)), collect(levels)))
        # MGLM's own refusal stands; at the boundary it is explained.
        reason = isempty(fit.reason) || isempty(flat) ? fit.reason :
            fit.reason * "; the counts show " * flat_text *
            (both_flat ? ", so use method multinomial" :
                         ", while '$other' is overdispersed, so method multinomial would " *
                         "understate its variance")
        for (k, j) in enumerate(order[1:end-1])
            est, se = fit.estimate[k], fit.se[k]
            if !isempty(reason)
                merge!(rows[j], Dict{String,Any}("status" => "failed", "note" => reason))
            elseif isnothing(est) || isnothing(se) || se <= 0 || isnothing(fit.pvalue[k])
                merge!(rows[j], Dict{String,Any}("status" => "failed",
                    "note" => "MGLM returned a non-finite estimate, standard error or p-value"))
            else
                merge!(rows[j], Dict{String,Any}(
                    "status" => "ok", "note" => "", "estimate" => est,
                    "log2_fold_change" => est / log(2), "standard_error" => se,
                    "statistic" => fit.statistic[k], "pvalue" => fit.pvalue[k]))
            end
        end
        merge!(rows[ref], Dict{String,Any}("status" => "reference",
            "note" => "the reference taxon: every other estimate is the change in that taxon's " *
                      "log ratio to this one, so it has no test of its own"))
        model = dm ? "Dirichlet-multinomial regression (MGLM::MGLMreg.fit, dist = \"DM\", a log " *
                     "link on every taxon's Dirichlet parameter, so each group has its own mean " *
                     "composition and overdispersion)" :
                     "Multinomial logit regression, fitted in closed form (each group's pooled " *
                     "composition is its maximum-likelihood estimate)"
        method_text = "$model of the composition of the $(length(order)) taxa passing " *
                      "min_prevalence with reads in both groups, conditioned on each sample's " *
                      "total; Wald z-test of the change in each taxon's log ratio to the " *
                      "reference taxon '$(taxa[ref])'; Benjamini-Hochberg adjustment over the " *
                      "fitted taxa" *
                      (dm ? "" : ". The multinomial has no overdispersion, so its standard " *
                                 "errors are too small when samples vary more than sampling " *
                                 "alone explains; the Dirichlet-multinomial allows for that")
        effect = Dict("key" => "log2_fold_change",
                      "label" => "log2 fold change of the ratio to $(taxa[ref])")
        size_factor_rows = Dict{String,Any}[]
        config_echo = Dict{String,Any}("method" => config.method,
                                       "min_prevalence" => config.min_prevalence,
                                       "mn_reference_taxon" => config.mn_reference_taxon)
        diagnostics["reference_taxon"] = String(taxa[ref])
        diagnostics["n_taxa_in_composition"] = length(order)
        if dm
            diagnostics["mglm"] = Dict{String,Any}(
                "distribution" => dist, "iterations" => fit.iterations,
                "log_likelihood" => fit.loglik, "warnings" => fit.warnings)
        else
            d = fit.dispersion
            overdispersed = !isnothing(d.pvalue) && d.pvalue < MN_DISPERSION_ALPHA
            diagnostics["multinomial"] = Dict{String,Any}(
                "fit" => "closed form", "log_likelihood" => fit.loglik,
                "pearson_chi2" => _num(d.pearson_chi2), "df" => d.df,
                "dispersion_ratio" => isnothing(d.ratio) ? nothing : _num(d.ratio),
                "dispersion_pvalue" => d.pvalue, "overdispersed" => overdispersed)
            # Sampling alone does not explain the variation between samples, so
            # every multinomial standard error is too small. The rows keep their
            # statistics, as the boundary rows do, and say by how much.
            if overdispersed
                note = "the samples vary more than multinomial sampling explains (Pearson " *
                       "chi-squared / df = $(round(d.ratio; sigdigits=3)) on $(d.df) df, p = " *
                       "$(round(d.pvalue; sigdigits=2))), so this standard error is about " *
                       "$(round(sqrt(d.ratio); sigdigits=3)) times too small and the p-value too " *
                       "small; method dirichlet_multinomial allows for overdispersion"
                for j in order[1:end-1]
                    rows[j]["status"] == "ok" && (rows[j]["note"] = note)
                end
            end
        end
        if dm && isempty(reason) && !isempty(flat)
            note = flat_text * "; a log-ratio contrast does not depend on that concentration, " *
                   "so the estimate stands" *
                   (both_flat ? ", and it equals the multinomial one, so method multinomial " *
                                "fits these counts as well" :
                                "; '$other' is overdispersed, so method multinomial would " *
                                "understate its variance")
            for j in order[1:end-1]
                rows[j]["status"] == "ok" &&
                    merge!(rows[j], Dict{String,Any}("status" => "boundary", "note" => note))
            end
        end
        if dm
            diagnostics["overdispersion"] = Dict{String,Any}(
                levels[g] => Dict{String,Any}("alpha0" => fit.alpha0[g], "theta" => theta[g])
                for g in 1:2)
        end
    end

    family = findall(r -> r["status"] in ("ok", "boundary") && !isnothing(r["pvalue"]), rows)
    if isempty(family)
        notes = unique(r["note"] for r in rows)
        error("no taxon could be fitted: " * join(first(notes, 5), " | "))
    end
    padj = bh_adjust([rows[j]["pvalue"] for j in family])
    for (k, j) in enumerate(family)
        rows[j]["padj"] = padj[k]
    end

    sort!(rows; by = r -> (isnothing(r["padj"]) ? 2.0 : r["padj"],
                           isnothing(r["pvalue"]) ? 2.0 : r["pvalue"], r["taxon"]))

    n_failed = count(r -> r["status"] == "failed", rows)
    merge!(diagnostics, Dict{String,Any}(
        "n_taxa" => length(taxa), "n_tested" => length(family), "n_failed" => n_failed,
        "n_boundary" => count(r -> r["status"] == "boundary", rows),
        "n_filtered" => count(r -> r["status"] == "filtered", rows)))
    Dict{String,Any}(
        "status" => n_failed == 0 ? "ok" : "partial",
        "method" => method_text,
        "effect" => effect,
        "groups" => Dict("reference" => String(reference), "contrast" => String(contrast)),
        "n_samples" => Dict(String(reference) => n_ref, String(contrast) => n_con),
        "size_factors" => size_factor_rows,
        "config" => config_echo,
        "diagnostics" => diagnostics,
        "rows" => rows,
    )
end

"""
    volcano_chart(result; alpha=0.05) -> Dict

A Plotly volcano plot of a `differential_abundance` result: the effect named by
`result["effect"]` (log2 fold change, or CLR difference) against -log10 of the
raw p-value, coloured by whether the BH-adjusted p-value is below `alpha`. Taxa
without a p-value are omitted here; they remain in the results table with their
reason.
"""
function volcano_chart(result::AbstractDict; alpha::Real=0.05)
    ref = result["groups"]["reference"]
    con = result["groups"]["contrast"]
    effect = get(result, "effect", Dict("key" => "log2_fold_change", "label" => "log2 fold change"))
    fitted = filter(r -> !isnothing(r["padj"]), result["rows"])
    colours = _palette_hex(2)
    traces = Any[]
    for (sig, name, colour) in ((false, "padj ≥ $alpha", colours[2]),
                                (true,  "padj < $alpha", colours[1]))
        sel = filter(r -> (r["padj"] < alpha) == sig, fitted)
        isempty(sel) && continue
        # A p-value that underflowed to 0 is drawn at the smallest positive
        # double and says so in its hover text.
        y = [-log10(max(r["pvalue"], floatmin(Float64))) for r in sel]
        text = [string(r["taxon"], "<br>padj = ", round(r["padj"]; sigdigits=3),
                       r["pvalue"] == 0 ? "<br>p underflowed to 0" : "") for r in sel]
        push!(traces, Dict{String,Any}(
            "type" => "scatter", "mode" => "markers", "name" => name,
            "x" => [r[effect["key"]] for r in sel], "y" => y,
            "text" => text, "hoverinfo" => "text+x+y",
            "marker" => Dict("color" => colour, "size" => 8),
        ))
    end
    layout = Dict{String,Any}(
        "title" => Dict("text" => "Differential abundance: $con vs $ref"),
        "xaxis" => Dict("title" => "$(effect["label"]) ($con vs $ref)", "zeroline" => true),
        "yaxis" => Dict("title" => "-log10 p"),
    )
    Dict("data" => traces, "layout" => layout)
end

end # module Differential
