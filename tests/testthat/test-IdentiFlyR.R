test_that("multiplication works", {
  expect_equal(2 * 2, 4)
})

test_that("choosePC uses all shape dimensions with large samples", {
  sdev = c(10:1, rep(1e-15, 4)) # 10 informative components, p = 7
  expect_equal(choosePC(sdev, p = 7, N = 200, g = 3), 10L)
})

test_that("choosePC drops collinear components", {
  sdev = c(5:1, rep(1e-10, 5)) # only 5 components have variance
  expect_message(n <- choosePC(sdev, p = 7, N = 200, g = 3), "correlated")
  expect_equal(n, 5L)
})

test_that("choosePC limits components when sample size is low", {
  sdev = 10:1
  expect_message(n <- choosePC(sdev, p = 7, N = 9, g = 3), "low sample size")
  expect_equal(n, 5L) # N - g - 1
  expect_error(choosePC(sdev, p = 7, N = 5, g = 3), "too small")
})

test_that("choosePC validates nPC", {
  sdev = 10:1
  expect_equal(choosePC(sdev, p = 7, N = 200, g = 3, nPC = 4), 4L)
  expect_error(choosePC(sdev, p = 7, N = 200, g = 3, nPC = 11), "not be greater")
  expect_error(choosePC(sdev, p = 7, N = 200, g = 3, nPC = 1), "2 or greater")
})

test_that("gmLdaData2xml works with reduced number of components", {
  coordinates = lineages[, -1]
  grVec = lineages$lineage
  file = tempfile(fileext = ".dw.xml")
  gmLdaData2xml(coordinates, grVec, file, nPC = 10)
  idData = xml2gmLdaData(file)
  expect_equal(dim(idData$coefficients), c(3L, ncol(coordinates)))
  id = gmLdaData2id(idData, coordinates, average = FALSE)
  expect_gt(mean(id$id[, "group"] == grVec), 0.8)
})

test_that("two groups give one LD and a histogram of LD1", {
  d = lineages[lineages$lineage %in% c("A", "M"), ]
  file = tempfile(fileext = ".dw.xml")
  gmLdaData2xml(d[, -1], as.character(d$lineage), file)
  idData = xml2gmLdaData(file)
  expect_equal(nrow(idData$coefficients), 1L)

  id = gmLdaData2id(idData, d[, -1], average = FALSE)
  expect_equal(id$id[, "group"], as.character(d$lineage))
  layers = sapply(id$plot$layers, function(l) class(l$geom)[1])
  expect_true("GeomBar" %in% layers) # histogram

  idMean = gmLdaData2id(idData, d[d$lineage == "M", -1])
  expect_equal(idMean$id[1, "group"], "M")
  expect_s3_class(idMean$plot, "ggplot")
})
