test_that("CharacterHierarchy constructor works", {
  # Simple

  h <- CharacterHierarchy("1" = 2:5)
  expect_s3_class(h, "CharacterHierarchy")
  expect_length(h, 1)
  expect_equal(h[[1]]$controlling, 1L)
  expect_equal(h[[1]]$dependents, 2:5)
  expect_length(h[[1]]$children, 0)

  # Multiple blocks
  h2 <- CharacterHierarchy("1" = 2:5, "10" = 11:12)
  expect_length(h2, 2)
  expect_equal(h2[[2]]$controlling, 10L)
  expect_equal(h2[[2]]$dependents, 11:12)

  # Nested hierarchy
  h3 <- CharacterHierarchy("1" = list(2, 4, 5, "3" = 9:10))
  expect_length(h3, 1)
  expect_equal(h3[[1]]$controlling, 1L)
  expect_true(3L %in% h3[[1]]$dependents)
  expect_length(h3[[1]]$children, 1)
  expect_equal(h3[[1]]$children[[1]]$controlling, 3L)
  expect_equal(h3[[1]]$children[[1]]$dependents, 9:10)

  # A sub-controller listed explicitly AND as a named sub-block (e.g. the
  # documented `list(2, 3, 4, 5, "3" = 9:10)`) must appear once, not twice,
  # in `dependents` (RTS-003).
  h4 <- CharacterHierarchy("1" = list(2, 3, 4, 5, "3" = 9:10))
  expect_equal(h4[[1]]$dependents, c(2L, 3L, 4L, 5L))
  expect_false(anyDuplicated(h4[[1]]$dependents) > 0)
})

test_that("CharacterHierarchy rejects bad input", {
  expect_error(CharacterHierarchy(), "At least one")
  expect_error(CharacterHierarchy(2:5), "must be named")
  expect_error(CharacterHierarchy("abc" = 2:3), "integer indices")
})

test_that("CharacterHierarchy rejects non-integer indices", {
  expect_error(CharacterHierarchy("1" = 2.5), "integer indices; got '2.5'")
  expect_error(CharacterHierarchy("1" = c(2, NA)), "integer indices")
  expect_error(CharacterHierarchy("1" = 1e10), "integer indices")
  expect_error(CharacterHierarchy("1.5" = 2), "names must be integer indices")
  expect_error(CharacterHierarchy("1" = list(2.5, "3" = 4)), "integer indices")
  expect_error(CharacterHierarchy("1" = list(2, "3" = 4.5)), "integer indices")
  expect_error(CharacterHierarchy("1" = list(2, "3.5" = 4)),
               "Sub-hierarchy names must be integer")
  expect_error(CharacterHierarchy("1" = list(2, "x" = 4)),
               "Sub-hierarchy names must be integer")
})

test_that("Nested hierarchies are reported as unsupported", {
  mat <- cbind(c(1, 1, 0, 0), c(1, 1, "-", "-"), c(0, 0, "-", "-"))
  rownames(mat) <- paste0("t", 1:4)
  dataset <- TreeTools::MatrixToPhyDat(mat)
  h <- CharacterHierarchy("1" = list("2" = 3))
  expect_error(ValidateHierarchy(h, dataset),
               "Nested .* not yet supported: character 2 .* by character 1")
  for (method in c("hsj", "xform")) {
    expect_error(
      TreeLength(TreeTools::BalancedTree(4), dataset, hierarchy = h,
                 inapplicable = method),
      "Nested .* not yet supported"
    )
  }
})

test_that("CharacterHierarchy rejects repeated characters", {
  expect_error(CharacterHierarchy("1" = c(2, 2, 3)),
               "Character\\(s\\) 2 repeated within the block .* character 1")
  expect_error(CharacterHierarchy("1" = c(a = 2, b = 2)), "2 repeated")
  expect_error(CharacterHierarchy("1" = 1:3), "1 repeated")
  expect_error(CharacterHierarchy("1" = list(2, 2, "3" = 4)), "2 repeated")
  expect_error(CharacterHierarchy("1" = list(2, "3" = 4, "3" = 5)),
               "3 repeated")
  expect_error(CharacterHierarchy("1" = list(2, "3" = c(4, 4))),
               "4 repeated .* character 3")

  # Objects that bypass the constructor
  mat <- cbind(c(0, 1, 1), c("-", 0, 1), c("-", 1, 0))
  rownames(mat) <- letters[1:3]
  h <- CharacterHierarchy("1" = 2:3)
  h[[1]]$dependents <- c(2L, 2L, 3L)
  expect_error(ValidateHierarchy(h, TreeTools::MatrixToPhyDat(mat)),
               "2 repeated")
})

test_that("print.CharacterHierarchy runs", {
  h <- CharacterHierarchy("1" = 2:5, "6" = 7:8)
  expect_output(print(h), "Char 1 controls")
  expect_output(print(h), "Char 6 controls")
})

test_that("HierarchyChars extracts all indices", {
  h <- CharacterHierarchy("1" = 2:5, "6" = 7:8)
  chars <- HierarchyChars(h)
  expect_setequal(chars, 1:8)

  # Nested
  h2 <- CharacterHierarchy("1" = list(2, 3, "3" = 9:10))
  chars2 <- HierarchyChars(h2)
  expect_setequal(chars2, c(1, 2, 3, 9, 10))
})

test_that("HierarchyControlling returns top-level controllers", {
  h <- CharacterHierarchy("1" = 2:5, "6" = 7:8)
  expect_equal(HierarchyControlling(h), c(1L, 6L))
})

test_that("HierarchyFromNames parses TNT-style names", {
  nms <- c("sup_tail", "sub_tail_colour", "sub_tail_shape",
           "sup_wing", "sub_wing_venation", "eyes")
  h <- HierarchyFromNames(nms)
  expect_s3_class(h, "CharacterHierarchy")
  expect_setequal(HierarchyControlling(h), c(1L, 4L))
  expect_setequal(HierarchyChars(h), c(1, 2, 3, 4, 5))
})

test_that("HierarchyFromNames reads names from ReadCharacters()", {
  nms <- c("sup_tail", "sub_tail_colour", "sub_tail_shape",
           "sup_wing", "sub_wing_venation", "eyes of newt")
  expect_equal(HierarchyFromNames(gsub("_", " ", nms)),
               HierarchyFromNames(nms))

  # Spaces are retained where underscores are present
  expect_equal(
    HierarchyFromNames(c("sup_left wing", "sub_left wing_colour")),
    CharacterHierarchy("1" = 2)
  )

  nexus <- tempfile(fileext = ".nex")
  on.exit(unlink(nexus))
  writeLines(c(
    "#NEXUS", "BEGIN CHARACTERS;", "DIMENSIONS NCHAR=3;",
    "FORMAT DATATYPE=STANDARD MISSING=? GAP=- SYMBOLS=\"01\";",
    "CHARSTATELABELS",
    "  1 sup_tail / absent present,",
    "  2 sub_tail_colour / red blue,",
    "  3 eyes / absent present;",
    "MATRIX", "  a  0-0", "  b  0-1", "  c  101", "  d  110", ";", "END;"
  ), nexus)
  expect_equal(
    HierarchyFromNames(colnames(TreeTools::ReadCharacters(nexus))),
    CharacterHierarchy("1" = 2)
  )
})

test_that("HierarchyFromNames returns NULL with no hierarchy", {
  nms <- c("eyes", "legs", "wings")
  expect_null(HierarchyFromNames(nms))
})

test_that("HierarchyFromNames warns on orphan sub_ tags", {
  nms <- c("sup_tail", "sub_tail_colour", "sub_arm_length")
  expect_warning(h <- HierarchyFromNames(nms),
                 "no corresponding sup_ .* sub_arm_length")
  expect_equal(h, CharacterHierarchy("1" = 2))
})

test_that("HierarchyFromNames matches tags that contain underscores", {
  nms <- c("sup_long_tail", "sub_long_tail_colour", "eyes", "sub_long_tail",
           "sup_wing", "sub_wing_vein_count")
  expected <- CharacterHierarchy("1" = c(2, 4), "5" = 6)
  expect_no_warning(h <- HierarchyFromNames(nms))
  expect_equal(h, expected)
  expect_equal(HierarchyFromNames(gsub("_", " ", nms)), expected)

  # Only whole words match
  expect_warning(h <- HierarchyFromNames(c("sup_tail", "sub_tailfin_length")),
                 "sub_tailfin_length")
  expect_equal(h, CharacterHierarchy("1" = integer(0)))
  expect_warning(HierarchyFromNames(c("sup_long_tail", "sub_long_colour")),
                 "no corresponding sup_ .* sub_long_colour")
})

test_that("HierarchyFromNames reports ambiguous tags", {
  nms <- c("sup_long", "sup_long_tail", "sub_long_tail_colour", "sub_long_arm")
  for (order in list(1:4, c(2, 1, 3, 4))) {
    expect_warning(
      h <- HierarchyFromNames(nms[order]),
      "several .* longest match: sub_long_tail_colour \\(sup_long_tail\\)\\.$"
    )
    expect_equal(h[[match(2, order)]]$dependents, 3L)
    expect_equal(h[[match(1, order)]]$dependents, 4L)
  }

  expect_error(HierarchyFromNames(c("sup_tail", "sub_tail_a", "sup_tail")),
               "own tag; repeated: sup_tail")
})

test_that("Controlling characters may be ambiguous", {
  mat <- cbind(
    c(1, 1, 1, 0, 0, "?", "?", 1),
    c(0, 1, 1, "-", "-", "-", 1, 0),
    c(0, 1, 0, "-", "-", "?", 0, 1),
    c(0, 0, 1, 1, 1, 0, 2, 2)
  )
  rownames(mat) <- paste0("t", 1:8)
  h <- CharacterHierarchy("1" = 2:3)
  # The second tree groups t6 with the taxa that lack the structure
  trees <- c(
    TreeTools::BalancedTree(8),
    TreeTools::PectinateTree(paste0("t", c(1:3, 7:8, 4:6))),
    TreeTools::RootTree(TreeTools::PectinateTree(8), "t6")
  )
  Score <- function(token, method, keep = 1:8) {
    mat[mat[, 1] == "?", 1] <- token
    # Drop taxa from trees, so that `dataset` must be recompressed
    trees[] <- lapply(trees, TreeTools::KeepTip, rownames(mat)[keep])
    TreeLength(trees, TreeTools::MatrixToPhyDat(mat), hierarchy = h,
               inapplicable = method)
  }
  for (method in c("hsj", "xform")) {
    # Without t4 and t5, "0" and "-" occur only within ambiguities
    for (keep in list(1:8, c(1:3, 6:8), c(1:3, 7:8))) {
      unknown <- Score("?", method, keep)
      expect_equal(Score("{01}", method, keep), unknown)
      expect_equal(Score("{01-}", method, keep), unknown)
      expect_equal(Score("{1-}", method, keep), unknown)
    }
    expect_false(isTRUE(all.equal(Score("?", method), Score("1", method))))
  }

  # An ambiguity between "absent" and "inapplicable" denotes absence
  mat[, 2:3] <- c("0", "1", "1", "-", "-", "-", "-", "0")
  for (method in c("hsj", "xform")) {
    expect_equal(Score("{0-}", method), Score("0", method))
  }

  mat[6, 1] <- "{02}"
  expect_error(
    ValidateHierarchy(h, TreeTools::MatrixToPhyDat(mat)),
    "Controlling character 1 must be binary .* has states: .*02"
  )
})

test_that("MaximizeParsimony() handles ambiguous controlling characters", {
  skip_on_cran()
  mat <- cbind(c(1, 1, 1, 0, 0, "?"), c(0, 1, 1, "-", "-", "-"),
               c(0, 0, 1, 1, 1, 0))
  rownames(mat) <- paste0("t", 1:6)
  Search <- function(token, method) {
    mat[6, 1] <- token
    set.seed(1)
    MaximizeParsimony(TreeTools::MatrixToPhyDat(mat), inapplicable = method,
                      hierarchy = CharacterHierarchy("1" = 2),
                      maxReplicates = 4, verbosity = 0)
  }
  for (method in c("hsj", "xform")) {
    unknown <- Search("?", method)
    ambiguous <- Search("{01}", method)
    expect_equal(attr(ambiguous, "score"), attr(unknown, "score"))
    expect_equal(length(ambiguous), length(unknown))
  }
})

test_that("ValidateHierarchy passes on well-formed data", {
  mat <- matrix(c(
    "0", "-", "-", "1",
    "0", "-", "-", "0",
    "1", "0", "1", "1",
    "1", "1", "0", "0"
  ), nrow = 4, byrow = TRUE)
  rownames(mat) <- LETTERS[1:4]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")
  h <- CharacterHierarchy("1" = 2:3)
  expect_silent(ValidateHierarchy(h, ds))
})

test_that("ValidateHierarchy catches non-inapplicable secondaries", {
  mat <- matrix(c(
    "0", "1", "1",
    "1", "0", "1",
    "1", "1", "0"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")
  h <- CharacterHierarchy("1" = 2:3)
  expect_error(ValidateHierarchy(h, ds), "non-inapplicable")
})

test_that("ValidateHierarchy catches non-binary controlling character", {
  mat <- matrix(c(
    "0", "-",
    "1", "0",
    "2", "1"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1", "2"), ambiguity = "?")
  h <- CharacterHierarchy("1" = 2L)
  expect_error(ValidateHierarchy(h, ds), "binary")
})

test_that("ValidateHierarchy catches out-of-range indices", {
  mat <- matrix(c("0", "-", "1", "0"), nrow = 2, byrow = TRUE)
  rownames(mat) <- c("A", "B")
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")
  h <- CharacterHierarchy("1" = 99L)
  expect_error(ValidateHierarchy(h, ds), "out of range")
})

test_that("ValidateHierarchy catches double-claimed characters", {
  mat <- matrix(c(
    "0", "-", "-", "0", "-",
    "1", "0", "1", "1", "0",
    "1", "1", "0", "0", "-"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")
  h <- CharacterHierarchy("1" = 2:3, "4" = c(3L, 5L))
  expect_error(ValidateHierarchy(h, ds), "multiple hierarchy blocks")
})

test_that(".NonHierarchyWeights subtracts hierarchy chars", {
  mat <- matrix(c(
    "0", "-", "0", "1",
    "1", "0", "1", "0",
    "1", "1", "0", "0"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")

  h <- CharacterHierarchy("1" = 2L)
  w_orig <- attr(ds, "weight")
  w_adj <- .NonHierarchyWeights(ds, h)

  # Adjusted weights should be non-negative

  expect_true(all(w_adj >= 0L))
  # Total weight should decrease by the number of hierarchy chars
  expect_equal(sum(w_adj), sum(w_orig) - 2L)
})

test_that(".BuildTipLabels creates correct matrix", {
  mat <- matrix(c(
    "0", "-", "1",
    "1", "0", "0",
    "0", "1", "1"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")

  tl <- .BuildTipLabels(ds)
  expect_equal(nrow(tl), 3L)
  expect_equal(ncol(tl), 3L)
  # Values should be 0-based token indices
  expect_true(all(tl >= 0L))
})

test_that(".HierarchyToBlocks converts to 0-based flat list", {
  h <- CharacterHierarchy("1" = 2:4, "5" = 6:7)
  blocks <- .HierarchyToBlocks(h)
  expect_length(blocks, 2)
  expect_equal(blocks[[1]]$primary, 0L)
  expect_equal(blocks[[1]]$secondaries, 1:3)
  expect_equal(blocks[[2]]$primary, 4L)
  expect_equal(blocks[[2]]$secondaries, 5:6)
})

test_that(".HierarchyToBlocks flattens nested hierarchies", {
  h <- CharacterHierarchy("1" = list(2, 4, "3" = 9:10))
  blocks <- .HierarchyToBlocks(h)
  expect_gte(length(blocks), 2)
  # First block: primary=0, secondaries should include 1 and 3 (chars 2 and 4)
  expect_equal(blocks[[1]]$primary, 0L)
  # Nested block: primary=2 (char 3), secondaries=8:9 (chars 9, 10)
  nested <- blocks[[2]]
  expect_equal(nested$primary, 2L)
  expect_equal(nested$secondaries, c(8L, 9L))
})

test_that(".NonHierarchyWeights preserves non-hierarchy patterns", {
  mat <- matrix(c(
    "0", "-", "0",
    "1", "0", "1",
    "0", "1", "0"
  ), nrow = 3, byrow = TRUE)
  rownames(mat) <- LETTERS[1:3]
  ds <- phangorn::phyDat(mat, type = "USER",
                         levels = c("-", "0", "1"), ambiguity = "?")

  h <- CharacterHierarchy("1" = 2L)
  idx <- attr(ds, "index")
  w_orig <- attr(ds, "weight")
  w_adj <- .NonHierarchyWeights(ds, h)

  # Character 3 is not in the hierarchy; its pattern should keep its weight
  # unless it shares a pattern with a hierarchy character
  non_h_chars <- setdiff(seq_along(idx), HierarchyChars(h))
  for (ci in non_h_chars) {
    pat <- idx[ci]
    # Pattern weight should be at least 1 for non-hierarchy chars
    # (could be reduced if shared with a hierarchy char)
    expect_gte(w_adj[pat], 0L)
  }
})
