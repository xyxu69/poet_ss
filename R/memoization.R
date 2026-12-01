# Bounded process-local memoization of deterministic training-only calculations.
# Full input identity is checked after hashing; no statistical rule depends on a
# cache hit, eviction, byte limit, or the order in which methods are run.
.pilot_cache <- new.env(parent = emptyenv())
pilot_cache_clear <- function() {
  .pilot_cache$entries <- list()
  .pilot_cache$clock <- 0
  .pilot_cache$hits <- 0L
  .pilot_cache$misses <- 0L
  invisible(NULL)
}
pilot_cache_clear()

pilot_cache_info <- function() {
  entries <- .pilot_cache$entries
  list(entries = length(entries), bytes = sum(vapply(entries, `[[`, 0.0, "bytes")),
       hits = .pilot_cache$hits, misses = .pilot_cache$misses,
       max_bytes = getOption("poet.cache.max_bytes", 96 * 1024^2),
       priority_kinds = getOption("poet.cache.priority_kinds", NULL))
}

.pilot_cached <- function(kind, inputs, compute) {
  enabled <- isTRUE(getOption("poet.cache.enabled", TRUE))
  budget <- as.numeric(getOption("poet.cache.max_bytes", 96 * 1024^2))
  capacity <- as.integer(getOption("poet.cache.entries_per_kind", 12L))
  if (!enabled || length(budget) != 1L || !is.finite(budget) || budget <= 0 ||
      length(capacity) != 1L || is.na(capacity) || capacity < 1L) return(compute())
  if (!requireNamespace("digest", quietly = TRUE)) return(compute())
  key <- paste0(kind, ":", digest::digest(inputs, algo = "sha256", serialize = TRUE))
  .pilot_cache$clock <- .pilot_cache$clock + 1
  cached <- .pilot_cache$entries[[key]]
  if (!is.null(cached) && identical(cached$inputs, inputs)) {
    cached$used <- .pilot_cache$clock
    .pilot_cache$entries[[key]] <- cached
    .pilot_cache$hits <- .pilot_cache$hits + 1L
    return(cached$value)
  }
  .pilot_cache$misses <- .pilot_cache$misses + 1L
  value <- compute()
  entry <- list(kind = kind, inputs = inputs, value = value, used = .pilot_cache$clock)
  entry$bytes <- as.numeric(object.size(entry))
  if (entry$bytes > budget) return(value)
  .pilot_cache$entries[[key]] <- entry
  repeat {
    entries <- .pilot_cache$entries
    same <- which(vapply(entries, function(x) identical(x$kind, kind), TRUE))
    over_kind <- length(same) > capacity
    over_bytes <- sum(vapply(entries, `[[`, 0.0, "bytes")) > budget
    if (!over_kind && !over_bytes) break
    eligible <- if (over_kind) same else {
      all_entries <- seq_along(entries)
      # An explicitly scoped caller may protect expensive reusable bases from
      # cheaper transient entries. This changes only global byte-budget LRU:
      # per-kind capacity and the total byte limit remain unconditional.
      # NULL (the default) follows the original global LRU path exactly.
      priority <- getOption("poet.cache.priority_kinds", NULL)
      if (is.character(priority) && length(priority)) {
        ordinary <- which(!vapply(entries,
          function(x) x$kind %in% priority, logical(1)))
        if (length(ordinary)) ordinary else all_entries
      } else all_entries
    }
    used <- vapply(entries[eligible], `[[`, 0.0, "used")
    .pilot_cache$entries[[eligible[which.min(used)]]] <- NULL
  }
  value
}

.cached_huber_center <- function(X, cfg, seed, squared = FALSE) {
  if (!exists(".pilot_cached", mode = "function")) return(huber_center(X, cfg, seed))
  inputs <- list(X = X, huber = cfg$huber, seed = seed, rng_kind = RNGkind(),
                 time_order = isTRUE(cfg$.time_order), gap = cfg$cv$portfolio_gap)
  .pilot_cached(if (squared) "huber_squared" else "huber_location", inputs,
                function() huber_center(X, cfg, seed))
}

.cached_spatial_kendall <- function(X) {
  .pilot_cached("spatial_kendall", list(X = X), function() spatial_kendall(X))
}

.cached_factor_count <- function(kind, X, cfg, compute) {
  .pilot_cached(kind, list(X = X, max_factors = cfg$portfolio$max_factors), compute)
}
