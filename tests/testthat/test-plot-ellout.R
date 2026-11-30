# plot_ellout() plots a smartpca .evec file with the confidence ellipses that
# smartpca writes to `elloutname`. The fixtures below use smartpca's own
# formats: a header line, then per sample a `sample:` line, four lines of
# numbers around a blank line, and `ellcoords: x0 y0 a b angle :: ci`.
# A file with one ellipse used to fail with "dim(X) must have a positive
# length", a file with none failed too, and every tilted ellipse was mirrored.

skip_if_not_installed("ggforce")

.evec_samples = data.frame(id = c("S1", "S2", "S3"), pc1 = c(0.1, -0.1, 0),
                           pc2 = c(0.2, 0.05, -0.2), pop = c("PopA", "PopA", "PopB"))

# Writes a .evec file (numoutevec: 2) for `samples` and an ellipse file holding
# `ell_lines` to a temp dir that lives as long as the calling test.
.local_ellout_files = function(ell_lines, samples = .evec_samples, env = parent.frame()) {
  dir = withr::local_tempdir(.local_envir = env)
  withr::local_options(readr.show_col_types = FALSE, .local_envir = env)
  evec = file.path(dir, "pca.evec")
  writeLines(c(paste0(sprintf("%20s ", "#eigvals:"), "    2.000     1.000 "),
               sprintf("%20s %10.4f  %10.4f  %15s", samples$id, samples$pc1, samples$pc2, samples$pop)),
             evec)
  ellfile = file.path(dir, "pca.ellout")
  writeLines(as.character(ell_lines), ellfile)
  list(evec = evec, ell = ellfile)
}

.ellout_header = function(ci = 0.95) sprintf("%9.3f :: %s ", ci, "pca.evec")

# The record smartpca writes for a sample at (x, y) whose PC1/PC2 jackknife
# covariance is `S`: semi-axes from the eigenvalues of `S` scaled to the
# chi-square(2) quantile, and minus the counter-clockwise angle of the major
# axis, as in EIGENSOFT's POPGEN/elldemo output.
.ellout_record = function(id, x, y, S, ci = 0.95) {
  e = eigen(S, symmetric = TRUE)
  z = -2 * log(1 - ci)
  v = e$vectors[, 1]
  c(sprintf("sample: %20s", id),
    sprintf("%15.9f %15.9f ", x, y),
    sprintf("%15.9f %15.9f ", x, y),
    "",
    sprintf("%15.9f %15.9f ", S[1, 1], S[1, 2]),
    sprintf("%15.9f %15.9f ", S[2, 1], S[2, 2]),
    sprintf("ellcoords: %10.4f %10.4f %15.9f %15.9f %15.9f  :: %9.3f",
            x, y, sqrt(z * e$values[1]), sqrt(z * e$values[2]), -atan(v[2] / v[1]), ci))
}

S_pos = matrix(c(1.5e-4, 4e-5, 4e-5, 9e-5), 2)   # major axis tilted up to the right
S_neg = matrix(c(8e-5, -3e-5, -3e-5, 2e-4), 2)   # major axis tilted up to the left

test_that("plot_ellout reads a file with a single ellipse", {
  f = .local_ellout_files(c(.ellout_header(), .ellout_record("S2", -0.1, 0.05, S_pos)))
  p = plot_ellout(f$evec, f$ell)
  expect_s3_class(p, "ggplot")
  e = p$data[!is.na(p$data$a), ]
  expect_equal(e$id, "S2")
  expect_equal(c(e$a, e$b, e$angle, e$ci), c(0.031914714, 0.020479319, -0.463647609, 0.95))
  # Samples with an ellipse are coloured by id, the rest by population.
  expect_equal(p$data$col, c("PopA", "S2", "PopB"))
})

test_that("plot_ellout pairs ellipses with sample: lines in file order", {
  f = .local_ellout_files(c(.ellout_header(),
                            .ellout_record("S3", 0, -0.2, S_neg),
                            .ellout_record("S1", 0.1, 0.2, S_pos, ci = 0.5)))
  p = plot_ellout(f$evec, f$ell)
  e = p$data[!is.na(p$data$a), ]
  expect_equal(e$id, c("S1", "S3"))  # rows keep the .evec order
  expect_equal(e$angle, c(-0.463647609, 1.338972522))
  expect_equal(e$ci, c(0.5, 0.95))
})

test_that("plot_ellout keeps only the points when the file has no ellipses", {
  # smartpca leaves the file empty without `ellconf:`, and writes only the
  # header without `elllistname:`.
  for (lines in list(character(0), .ellout_header())) {
    f = .local_ellout_files(lines)
    p = plot_ellout(f$evec, f$ell)
    expect_equal(p$data$id, c("S1", "S2", "S3"))
    expect_true(all(is.na(p$data$a)))
    expect_equal(p$data$col, p$data$pop)
  }
})

test_that("plot_ellout reads the records out of a smartpca log", {
  # Without `elloutname:` smartpca prints the records into its log, next to
  # other lines that start with "ell", and with the ellipse's eigenvectors and
  # a blank line before each `ellcoords:` line.
  rec = .ellout_record("S2", -0.1, 0.05, S_pos)
  f = .local_ellout_files(c("elllistname: ell.list", "ellconf: 0.95",
                            sprintf("elllist: %3d %20s", 0, "S2"), .ellout_header(),
                            rec[1:6], "    0.894427191     0.447213595 ",
                            "   -0.447213595     0.894427191 ", "", rec[7]))
  p = plot_ellout(f$evec, f$ell)
  e = p$data[!is.na(p$data$a), ]
  expect_equal(e$id, "S2")
  expect_equal(e$angle, -0.463647609)
})

test_that("plot_ellout draws each ellipse on its covariance's confidence contour", {
  for (S in list(S_pos, S_neg)) {
    f = .local_ellout_files(c(.ellout_header(), .ellout_record("S1", 0.1, 0.2, S)),
                            samples = .evec_samples[1, ])
    ell = ggplot2::layer_data(plot_ellout(f$evec, f$ell), 2)
    expect_equal(sign(cor(ell$x, ell$y)), sign(S[1, 2]))
    # Every vertex lies on the 95% chi-square contour of S, which pins down the
    # tilt, both semi-axes and the centre.
    d = cbind(ell$x - 0.1, ell$y - 0.2)
    expect_equal(rowSums((d %*% solve(S)) * d), rep(-2 * log(0.05), nrow(d)), tolerance = 1e-6)
  }
})

test_that("plot_ellout rejects ellipse files whose lines it cannot pair or parse", {
  s1 = .ellout_record("S1", 0.1, 0.2, S_pos)
  s3 = .ellout_record("S3", 0, -0.2, S_neg)
  # Two ellipses for one sample: this used to give S1 both ellipses silently.
  f = .local_ellout_files(c(.ellout_header(), s1, s1[7]))
  expect_error(plot_ellout(f$evec, f$ell), "found 1 'sample:' and 2 'ellcoords:' lines")
  # Equal counts, but S1's ellipse comes after the S3 line.
  f = .local_ellout_files(c(.ellout_header(), s1[1], s3[1], s1[7], s3[7]))
  expect_error(plot_ellout(f$evec, f$ell), "must be followed by one 'ellcoords:' line")
  f = .local_ellout_files(c(.ellout_header(), s1[1:6], "ellcoords: 0.1 0.2 0.03 0.02 -0.46 0.95"))
  expect_error(plot_ellout(f$evec, f$ell), "Line 8 of ellfile has 7 fields")
  f = .local_ellout_files(c(.ellout_header(), s1[1:6], paste(s1[7], "0.5")))
  expect_error(plot_ellout(f$evec, f$ell), "Line 8 of ellfile has 9 fields")
})
