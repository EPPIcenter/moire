# Recovery tests fit the model at a size where the estimate means something
# and take minutes each. They run with MOIRE_SLOW_TESTS=true (make
# test-slow), which a change to a sampler move or the observation model
# needs; CRAN never runs them.
skip_unless_slow <- function() {
  skip_on_cran()
  skip_if_not(
    identical(Sys.getenv("MOIRE_SLOW_TESTS"), "true"),
    "slow recovery test; set MOIRE_SLOW_TESTS=true or run make test-slow"
  )
}
