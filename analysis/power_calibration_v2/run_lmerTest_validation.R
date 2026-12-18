#!/usr/bin/env Rscript
# External small-sample validation. NOT RUN in the Python-only audit environment.
# Requires lmerTest and pbkrtest. This script does not alter PREREG v1.2.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript run_lmerTest_validation.R validation_fixture.csv output.json")
}
input <- args[[1]]
output <- args[[2]]
if (!requireNamespace("lmerTest", quietly = TRUE) ||
    !requireNamespace("pbkrtest", quietly = TRUE) ||
    !requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Install lmerTest, pbkrtest, and jsonlite before running this validation")
}
d <- read.csv(input)
stopifnot(nrow(d) == 48, length(unique(d$clone_id)) == 12,
          length(unique(d$batch_id)) == 24)
d$genotype <- factor(d$genotype)
d$background <- factor(d$background)
d$clone_id <- factor(d$clone_id)
d$batch_id <- factor(d$batch_id)
fit <- lmerTest::lmer(
  y ~ genotype * background + (1 | clone_id) + (1 | clone_id:batch_id),
  data = d, REML = TRUE
)
contrast <- matrix(c(0, 1, 0, 0.5), nrow = 1)
colnames(contrast) <- names(lme4::fixef(fit))
satterthwaite <- lmerTest::contest(fit, L = contrast, ddf = "Satterthwaite")
kenward_roger <- lmerTest::contest(fit, L = contrast, ddf = "Kenward-Roger")
result <- list(
  status = "external_R_validation",
  fixture_rows = nrow(d),
  clones = length(unique(d$clone_id)),
  batches = length(unique(d$batch_id)),
  satterthwaite = as.list(satterthwaite),
  kenward_roger = as.list(kenward_roger),
  sessionInfo = capture.output(sessionInfo())
)
jsonlite::write_json(result, output, auto_unbox = TRUE, pretty = TRUE, digits = NA)
print(result)
