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

linXml = function() {
  file = tempfile(fileext = ".dw.xml")
  gmLdaData2xml(lineages[, -1], lineages$lineage, file)
  file
}

test_that("very atypical sample is assigned to the nearest group", {
  idData = xml2gmLdaData(linXml())
  Y = lineages[1, -1]
  Y[1, 1:6] = Y[1, 1:6] + 2 # distort the wing far beyond any group
  id = gmLdaData2id(idData, Y, average = FALSE)
  expect_equal(id$id$group, colnames(id$MD2)[which.min(id$MD2[1, ])])
  expect_true(id$id$group %in% rownames(idData$means))
})

test_that("factor grouping with unused levels works", {
  d = lineages[lineages$lineage %in% c("A", "M"), ]
  gf = factor(d$lineage, levels = c("A", "C", "M", "O"))
  file = tempfile(fileext = ".dw.xml")
  expect_no_error(gmLdaData2xml(d[, -1], gf, file))
  expect_equal(rownames(xml2gmLdaData(file)$means), c("A", "M"))
})

test_that("grouping variable is validated", {
  X = lineages[, -1]
  g = lineages$lineage
  file = tempfile(fileext = ".dw.xml")
  expect_error(gmLdaData2xml(X, g[-1], file), "Length of grVec")
  g2 = g; g2[1] = NA
  expect_error(gmLdaData2xml(X, g2, file), "missing values")
  g3 = g; g3[g3 == "A"] = "means"
  expect_error(gmLdaData2xml(X, g3, file), "cannot be")
})

test_that("reading XML is not confused by a group named like a matrix", {
  file = linXml()
  txt = readLines(file)
  txt = gsub('id="A"', 'id="means"', txt, fixed = TRUE)
  file2 = tempfile(fileext = ".dw.xml")
  writeLines(txt, file2)
  idData = xml2gmLdaData(file2)
  expect_equal(nrow(idData$means), 4L)
  expect_equal(names(idData$covariances), rownames(idData$means))
  expect_equal(dim(idData$covariances[["means"]]), c(3L, 3L))
})

test_that("unknown samples are black regardless of group names", {
  d = lineages
  d$lineage[d$lineage == "O"] = "ż" # sorts after "zzz" in some locales
  file = tempfile(fileext = ".dw.xml")
  gmLdaData2xml(d[, -1], d$lineage, file)
  id = gmLdaData2id(xml2gmLdaData(file), d[1:5, -1], average = FALSE)
  built = ggplot2::ggplot_build(id$plot)
  points = built$data[[length(built$data)]]
  expect_true(all(points$colour == "black"))
})
