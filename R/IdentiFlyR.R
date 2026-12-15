# read matrix from XML
xm2matrix = function(inXML){
  # extract header
  header = xml2::xml_find_first(inXML, ".//header")
  headerTxt = xml2::xml_text(header)
  headerTxt = trimws(headerTxt)
  headerLst = strsplit(headerTxt, "\t")

  # extract rows
  rowsXML = xml2::xml_find_all(inXML, ".//vector")
  rowLst = list()
  rowNames = vector()
  for (i in 1:length(rowsXML)) {
    rowTxt = xml2::xml_text(rowsXML[[i]])
    rowTxt = trimws(rowTxt)
    rowVal = strsplit(rowTxt, "\t")
    rowVal = as.numeric(rowVal[[1]])
    rowLst[[i]] = rowVal

    # extract row attribute
    rowAtr = xml2::xml_attr(rowsXML[[i]], "id")
    rowAtr = trimws(rowAtr)
    rowNames = c(rowNames, rowAtr)
  }
  mat = do.call(rbind, rowLst)
  colnames(mat) = headerLst[[1]]
  rownames(mat) = rowNames
  return(mat)
}

# convert vector to XML
vector2XML = function(inVec, inId, outXML){
  inVec = as.character(inVec)
  inVec = paste(inVec, collapse = "\t")
  inVec = c("\t", inVec, "\t") # pad with tabulators for spreadsheet
  outXML$addTag("vector", inVec, attrs = c(id=inId))
}

# convert matrix to XML
matrix2XML = function(inMat, inId, outXML){
  outXML$addTag("matrix", close = FALSE, attrs = c(id=inId))
  header = as.character(colnames(inMat))
  header = paste(header, collapse = "\t")
  header = c("\t", header, "\t")
  outXML$addTag("header", header)

  for (i in 1:nrow(inMat)) {
    vector2XML(inMat[i,], rownames(inMat)[i], outXML)
  }
  outXML$closeTag() # matrix
}

# choose number of principal components used in LDA
#   sdev - standard deviations of principal components
#   p - number of landmarks
#   N - number of specimens
#   g - number of groups
choosePC = function(sdev, p, N, g, nPC = NULL, tol = 1e-3){
  maxShape = 2*p - 4 # dimensionality of shape space after GPA
  maxRank = sum(sdev > tol * sdev[1]) # non-collinear components
  maxSize = N - g - 1 # pooled within-group covariance must be non-singular
  maxPC = min(maxShape, maxRank, maxSize)

  if(maxPC < 2)
    stop("Sample size is too small for LDA: at least ", g + 3,
         " specimens are needed for ", g, " groups.")

  if(is.null(nPC)){
    nPC = maxPC
    if(nPC < maxShape){
      reason = c()
      if(maxRank < maxShape) reason = c(reason, "correlated variables")
      if(maxSize < maxShape) reason = c(reason, "low sample size")
      message("Using ", nPC, " of ", maxShape, " principal components in LDA",
              " (", paste(reason, collapse = " and "), ").")
    }
  } else {
    if(length(nPC) != 1 || !is.numeric(nPC) || nPC != round(nPC) || nPC < 2)
      stop("nPC should be a single integer equal to 2 or greater.")
    if(nPC > maxPC)
      stop("nPC should not be greater than ", maxPC, ".")
  }
  return(as.integer(nPC))
}

#' Create XML document with classification data
#'
#' @param inData a matrix-like R object, with at least six columns
#' @param grVec a vector with grouping variable, one value for each row of
#'   \code{inData}. Group names cannot be reference, means or coefficients.
#' @param file a character string with file name
#' @param prototype an optional character string with prototype file name. It is used by IdentiFly to describe landmarks.
#' @param nPC an optional number of principal components used in linear
#'   discriminant analysis. By default (\code{NULL}) it is chosen
#'   automatically: only the most important principal components are used
#'   when sample size is low or variables are correlated (see Details).
#' @param tol tolerance used to drop principal components with negligible
#'   variance. A component is dropped when its standard deviation is smaller
#'   than \code{tol} times the standard deviation of the first component.
#'
#' @details
#' After Procrustes superimposition the coordinates are highly correlated and
#' the shape space has \code{2p - 4} dimensions, where \code{p} is the number of
#' landmarks. Therefore, principal component analysis is performed first and
#' LDA is calculated from principal component scores. The resulting LDA
#' coefficients are transformed back to the space of aligned coordinates, so
#' the XML file has the same format irrespective of the number of components.
#'
#' When \code{nPC} is \code{NULL} the number of components is the smallest of:
#' \itemize{
#'   \item \code{2p - 4}, the dimensionality of shape space;
#'   \item number of components with non-negligible variance (see \code{tol}),
#'     which removes collinear (perfectly correlated) variables;
#'   \item \code{N - g - 1}, where \code{N} is the number of specimens and
#'     \code{g} the number of groups, which keeps the pooled within-group
#'     covariance matrix non-singular when sample size is low.
#' }
#' A message is printed when fewer than \code{2p - 4} components are used.
#' Lower \code{nPC} can be set manually to reduce overfitting in small samples.
#'
#' @export
#'
#' @examples
#' data(lineages)
#' grVec = lineages$lineage
#' coordinates = lineages[,-1] # remove the first column
#' gmLdaData2xml(coordinates, grVec, "apis-mellifera-lineage.dw.xml")
#' idData = xml2gmLdaData("apis-mellifera-lineage.dw.xml")
#' id = gmLdaData2id(idData, coordinates, average = FALSE)
#' id$plot
gmLdaData2xml = function(inData, grVec, file, prototype = "",
                         nPC = NULL, tol = 1e-3){

  # Error detection
  if((ncol(inData) %% 2) != 0)
    stop("Number of columns should be even.")
  if(ncol(inData) < 6)
    stop("Number of columns should be 6 or greater.")
  if(length(grVec) != nrow(inData))
    stop("Length of grVec should be equal to number of rows of inData.")
  if(anyNA(grVec))
    stop("grVec should not contain missing values.")
  # use only groups present in data (factor can have unused levels)
  grVec = droplevels(as.factor(grVec))
  reserved = c("reference", "means", "coefficients")
  if(any(levels(grVec) %in% reserved))
    stop("Group names cannot be: ", paste(reserved, collapse = ", "), ".")

  p = ncol(inData)/2
  k = 2

  # create coordinates names used by IdentiFly
  xyNames = c("x1", "y1")
  for (i in 2:p) {
    xyNames = c(xyNames, paste0("x", i))
    xyNames = c(xyNames, paste0("y", i))
  }

  ## Alignment of landmark configurations

  # Convert 2D array into a 3D array
  inData.3D = geomorph::arrayspecs(inData, p, k)
  # Align the coordinates using Generalized Procrustes Analysis
  GPA = geomorph::gpagen(inData.3D, print.progress = FALSE)
  # Convert 3D array into a 2D array - opposite to arrayspecs
  data = geomorph::two.d.array(GPA$coords)
  colnames(data) = xyNames

  XML = XML::xmlOutputDOM("identifly", attrs=c(version="1.8"))
  XML$addTag("lda", close=FALSE)

  reference = colMeans(data)
  reference = as.matrix(t(reference))

  colnames(reference) = xyNames
  rownames(reference) = c("reference")
  matrix2XML(reference, "reference", XML)

  means = stats::aggregate(data, by = list(grVec), FUN = mean)
  rownames(means) = means$Group.1
  means[,"Group.1"] = NULL
  colnames(means) = xyNames
  matrix2XML(means, "means", XML)

  n = length(unique(grVec)) # number of groups

  ## Reduce dimensionality with PCA before LDA
  PCA <- stats::prcomp(data)
  nPC = choosePC(PCA$sdev, p, nrow(data), n, nPC, tol)
  data = as.matrix(data) %*% PCA$rotation[, 1:nPC, drop = FALSE]
  LDA = MASS::lda(data, grVec, prior=rep(1/n, n))

  scores = as.matrix(data) %*% LDA$scaling
  scores = as.data.frame(scores)

  groups = rownames(means)
  covariances = lapply(groups, function(x)stats::cov(scores[grVec==x, , drop = FALSE]))
  XML$addTag("covariances", close=FALSE)
  for (i in 1:length(groups)) {
    matrix2XML(covariances[[i]], groups[i], XML)
  }
  XML$closeTag() # covariances

  # coefficients = t(LDA$scaling)
  coefficients = t(PCA$rotation[, 1:nPC, drop = FALSE] %*% LDA$scaling)
  colnames(coefficients) = xyNames
  matrix2XML(coefficients, "coefficients", XML)

  XML$closeTag() # lda

  if(prototype!="")
    XML$addTag("prototype", close=TRUE, attrs = c(file=prototype))

  XML::saveXML(XML$value(), file=file,
               prefix = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
}

#' Read classification data from XML file
#'
#' @param path a file name with xml document
#'
#' @return list of classification data
#' \itemize{
#'   \item reference - matrix with reference configuration.
#'   \item means - matrix with class means.
#'   \item covariances - list of covariance matrices.
#'   \item coefficients - matrix with LDA coefficients.
#' }
#'
#' @export
#'
#' @examples
#' xmlPath = system.file("extdata",
#'                       "apis-mellifera-queens-workers-drones.dw.xml",
#'                       package="IdentiFlyR")
#' idData = xml2gmLdaData(xmlPath)
#' data(lineages)
#' unknownData <- lineages[,-1]
#' id = gmLdaData2id(idData, unknownData, average = FALSE)
#' id$plot
xml2gmLdaData = function(path){
  XML = xml2::read_xml(path)

  # extract lda
  ldaXML = xml2::xml_find_first(XML, ".//lda")
  # reference, means and coefficients are direct children of lda,
  # covariance matrices are inside the covariances element
  matrices = xml2::xml_find_all(ldaXML, "./matrix")
  covMatrices = xml2::xml_find_all(ldaXML, "./covariances/matrix")

  # extract reference
  referenceXML = matrices[xml2::xml_attr(matrices, "id")=="reference"]
  referenceMat = xm2matrix(referenceXML)

  # extract means
  meansXML = matrices[xml2::xml_attr(matrices, "id")=="means"]
  meansMat = xm2matrix(meansXML)

  # extract covariances
  rowNames = rownames(meansMat)
  covariances = list()
  for (i in 1:length(rowNames)) {
    covXML = covMatrices[xml2::xml_attr(covMatrices, "id")==rowNames[i]]
    if(length(covXML) != 1)
      stop("Covariance matrix of group ", rowNames[i], " not found.")
    covMat = xm2matrix(covXML)
    covariances[[i]] = covMat
    names(covariances)[i] = rowNames[i]
  }

  # extract coefficients
  coefficientsXML = matrices[xml2::xml_attr(matrices, "id")=="coefficients"]
  coefficientsMat = xm2matrix(coefficientsXML)

  return(list("reference" = referenceMat,
              "means" = meansMat,
              "covariances" = covariances,
              "coefficients" = coefficientsMat))
}


#' Classify unknown samples using identification data
#'
#' @param idData a list of identification data
#' @param data a matrix of unknown data to classify
#' @param average an optionally Boolean variable indicating if rows are averaged
#'
#' @return list of id data
#' \itemize{
#'   \item id - data frame with 2 columns: group with the smallest Mahalanobis
#'     distance and its probability.
#'   \item P - data frame with probabilities for each group (see Details).
#'   \item MD2 - data frame with squared Mahalanobis distances.
#'   \item LD - data frame with linear discriminant scores.
#'   \item plot - ggplot2 plot. With two groups (one linear discriminant) it is
#'     a histogram of LD1, otherwise a plot of LD1 and LD2 with 95\% ellipses.
#' }
#'
#' @details
#' Squared Mahalanobis distance to each group is calculated in the space of
#' linear discriminants using the covariance matrix of that group. Probability
#' P is the upper tail of the chi-square distribution with degrees of freedom
#' equal to the number of linear discriminants. It shows how typical the
#' sample is for a group; it is not a posterior probability, so probabilities
#' of all groups do not sum to 1 and can be low for all groups when the sample
#' does not belong to any of them.
#'
#' When \code{average = TRUE} the averaged sample is compared with covariance
#' matrices stored in the classification data. This is appropriate when the
#' classification data were calculated from averaged samples (for example
#' colony means). If they were calculated from individual specimens, the
#' probability of an averaged sample is overestimated.
#'
#' @export
#'
#' @examples
#' xmlPath = system.file("extdata",
#'                       "apis-mellifera-queens-workers-drones.dw.xml",
#'                       package="IdentiFlyR")
#' idData = xml2gmLdaData(xmlPath)
#' data(lineages)
#' unknownData <- lineages[,-1]
#' id <- gmLdaData2id(idData, unknownData)
gmLdaData2id = function(idData, data, average = TRUE){
  # calculate means LD by matrix multiplication
  meansLD = idData$means %*% t(idData$coefficients)

  if(ncol(data) != ncol(idData$reference))
    stop("number of columns differes between reference and data")
  p = ncol(data)/2
  k = 2

  # Convert from 2D to 3D array
  data.3D = geomorph::arrayspecs(data, p, k)

  # convert reference from 1D to 2D
  reference = matrix(idData$reference, ncol=2, byrow = TRUE)

  if(average) {
    # Align the coordinates using Generalized Procrustes Analysis
    GPA = geomorph::gpagen(data.3D, print.progress = FALSE)
    # Consensus configuration of the unknown sample
    unknownConsensus = GPA$consensus

    # Align unknown consensus with reference
    unknownOPA = shapes::procOPA(reference, unknownConsensus)
    unknownAligned = unknownOPA$Bhat

    # convert aligned data from 2D to 1D
    unknownAligned = matrix(t(unknownAligned), nrow=1)

    # calculate LD scores
    LdTab = unknownAligned %*% t(idData$coefficients)
    LdTab = as.data.frame(LdTab)

  } else
  {
    # calculate lda scores for all wings
    LD.list = vector(mode = "list", length = nrow(data))
    for (r in 1:nrow(data)) {
      # Align unknown consensus with reference
      unknownOPA = shapes::procOPA(reference, data.3D[,,r])
      unknownAligned = matrix(t(unknownOPA$Bhat), nrow=1) # convert from 2D to 1D
      LD.row = unknownAligned %*% t(idData$coefficients)
      LD.list[[r]] = LD.row
    }
    LdTab = do.call(rbind, LD.list)
    rownames(LdTab) = rownames(data)
    LdTab = as.data.frame(LdTab)
  }

  id = classifyMatLD(LdTab, meansLD, idData$covariances)

  if(ncol(meansLD) == 1) {
    # only one linear discriminant (two groups): histogram of LD1
    plot = ldHistogram(meansLD, idData$covariances, LdTab)
  } else {
    # group colours are named, unknown samples are always black
    colours = grDevices::rainbow(nrow(meansLD))
    names(colours) = rownames(meansLD)
    plot = covEllipses(meansLD, idData$covariances) +
      ggplot2::geom_point(LdTab, mapping=ggplot2::aes(x = LD1, y = LD2),
                          colour = "black", inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = colours)
  }

  return(list("id" = id$id,
              "P" = id$P,
              "MD2" = id$MD2,
              "LD" = LdTab,
              "plot" = plot))
}

# calculate Mahalnanobis distances for data in one vector
classifyVecLD = function(unknown.LD, means, covariances){
  groups = rownames(means)
  # squared Mahalanobis distance in k dimensions follows chi-square with k df
  df = ncol(unknown.LD)
  idList = list() # empty list for results
  for (i in 1:length(groups)) {
    MD = stats::mahalanobis(unknown.LD, means[i, ], as.matrix(covariances[[i]]))
    P = stats::pchisq(MD, df=df, lower.tail=FALSE)
    idList[[i]] = c(MD, P)
  }
  idMat = do.call(rbind, idList)

  # The sample is assigned to the group with the smallest distance, which is
  # the group with the highest P. Distance is used because P can be 0 for
  # all groups when the sample is very atypical.
  best = which.min(idMat[, 1])
  outMax = data.frame("group" = groups[best], "P" = idMat[best, 2])

  colnames(idMat) = c("MD2", "P")
  rownames(idMat) = rownames(means)

  return(list("maxGroup" = outMax,
              "classTab" = idMat))
}

# calculate Mahalnanobis distances for each row in a matrix
classifyMatLD = function(unknown.LD, means, covariances){
  idList = list() # empty list for results
  MDList = list()
  PList = list()
  for (i in 1:nrow(unknown.LD)) {
    outRow = classifyVecLD(unknown.LD[i, , drop = FALSE], means, covariances)
    idList[[i]] = outRow$maxGroup
    MDList[[i]] = outRow$classTab[,1]
    PList[[i]] = outRow$classTab[,2]
  }
  idMat = do.call(rbind, idList)
  rownames(idMat) = rownames(unknown.LD)
  MDMat = do.call(rbind, MDList)
  rownames(MDMat) = rownames(unknown.LD)
  PMat = do.call(rbind, PList)
  rownames(PMat) = rownames(unknown.LD)

  return(list("id" = idMat,
              "MD2" = MDMat,
              "P" = PMat))
}

#' Classify unknown data using data from XML file
#'
#' @param path a file name with xml document
#' @param data a matrix of unknown data to classify
#' @param average an optionally Boolean variable indicating if rows are averaged
#'
#' @return list of id data, as returned by \code{\link{gmLdaData2id}}
#' \itemize{
#'   \item id - data frame with 2 columns: group and probability.
#'   \item P - data frame with probabilities for each group.
#'   \item MD2 - data frame with squared Mahalanobis distances.
#'   \item LD - data frame with linear discriminant scores.
#'   \item plot - ggplot2 plot.
#' }
#'
#' @export
#'
#' @examples
#' xmlPath = system.file("extdata",
#'                       "apis-mellifera-queens-workers-drones.dw.xml",
#'                       package="IdentiFlyR")
#' data(lineages)
#' unknownData <- lineages[,-1]
#' id <- xml2id(xmlPath, unknownData)
xml2id = function(path, data, average = TRUE){
  idData = xml2gmLdaData(path)
  return(gmLdaData2id(idData, data, average))
}


# Plot histogram of LD1 of unknown samples with normal distributions of groups.
# Used when there is only one linear discriminant (two groups).
#   means - matrix with one column of group means of LD1
#   covariances - list of 1x1 covariance matrices (variances of LD1)
#   LdTab - data frame with column LD1 of unknown samples
ldHistogram = function(means, covariances, LdTab){
  groups = rownames(means)
  sds = sapply(covariances, function(co) sqrt(as.matrix(co)[1, 1]))
  mus = means[, 1]

  # normal density curves of groups
  xMin = min(mus - 4*sds, LdTab$LD1)
  xMax = max(mus + 4*sds, LdTab$LD1)
  xSeq = seq(xMin, xMax, length.out = 200)
  curves = do.call(rbind, lapply(seq_along(groups), function(i)
    data.frame(LD1 = xSeq,
               density = stats::dnorm(xSeq, mus[i], sds[i]),
               group = groups[i])))
  labels = data.frame(LD1 = mus,
                      density = stats::dnorm(mus, mus, sds),
                      group = groups)

  colours = grDevices::rainbow(length(groups))
  names(colours) = groups

  plot = ggplot2::ggplot(curves, ggplot2::aes(x = LD1, y = density))
  if(nrow(LdTab) > 1) {
    plot = plot +
      ggplot2::geom_histogram(LdTab,
                              mapping = ggplot2::aes(x = LD1, y = ggplot2::after_stat(density)),
                              bins = max(5, min(30, ceiling(sqrt(nrow(LdTab))))),
                              fill = "grey70", colour = "black", inherit.aes = FALSE)
  } else {
    # a single (averaged) sample is shown as a vertical line
    plot = plot +
      ggplot2::geom_vline(xintercept = LdTab$LD1[1], colour = "black")
  }
  plot +
    ggplot2::geom_line(ggplot2::aes(colour = group)) +
    ggrepel::geom_label_repel(labels,
                              mapping = ggplot2::aes(label = group, colour = group),
                              nudge_y = 0.05 * max(labels$density)) +
    ggplot2::scale_color_manual(values = colours) +
    ggplot2::theme(legend.position = "none")
}

#' Plot ellipses using covariance matrices without access to raw data
#'
#' @param means a matrix-like R object, with at least two dimensions
#' @param covariances a matrix-like R object, with at least two dimensions
#' @param x index of data for the x axis
#' @param y index of data for the y axis
#'
#' @return ggplot2 plot
#' @export
#'
#' @examples
#' xmlPath = system.file("extdata",
#'                       "apis-mellifera-queens-workers-drones.dw.xml",
#'                       package="IdentiFlyR")
#' idData = xml2gmLdaData(xmlPath)
#' idMeans = idData$means %*% t(idData$coefficients)
#' covEllipses(idMeans, idData$covariances)
covEllipses = function(means, covariances, x = 1, y = 2){
  chi = sqrt(stats::qchisq(0.95, 2)) # Chi-Square value for probability 95%

  groups = rownames(means)
  ellipseList = list()
  for (i in 1:length(groups)) {
    x0 = means[i, x]
    y0 = means[i, y]

    co = covariances[[i]]
    covMat = cbind(c(co[x,x], co[x,y]),
                   c(co[x,y], co[y,y]))
    # covMat = covMat[1:2, 1:2]
    covEigen = eigen(covMat)

    a = chi*sqrt(covEigen$values[1]);
    b = chi*sqrt(covEigen$values[2]);
    angle = atan2(covEigen$vectors[2,1], covEigen$vectors[1,1])

    ellipse = c(x0, y0, a, b, angle)
    ellipseList[[i]] = ellipse
  }
  ellipses = do.call(rbind, ellipseList)
  LDx = paste0("LD", x)
  LDy = paste0("LD", y)
  colnames(ellipses) = c(LDx, LDy, "a", "b", "angle")
  rownames(ellipses) = groups
  ellipses = as.data.frame(ellipses)

  ggplot2::ggplot(ellipses, ggplot2::aes(x = !! ggplot2::ensym(LDx),
                                         y = !! ggplot2::ensym(LDy),
                                         color = rownames(ellipses)) ) +
    ggplot2::geom_point() +
    ggplot2::coord_fixed() +
    ggforce::geom_ellipse(ellipses, mapping = ggplot2::aes(x0 = !! ggplot2::ensym(LDx),
                                                           y0 = !! ggplot2::ensym(LDy),
                                                           a = a, b = b, angle = angle)) +
    ggrepel::geom_label_repel( ggplot2::aes(label = rownames(ellipses), size = NULL), nudge_y = 0.75) +
    ggplot2::theme(legend.position="none")
}

#' Reorder 2D landmarks using column names
#'
#' @param inData a matrix-like R object, with two dimensions
#' @param newOrder a numerical vector with new order of landmarks
#'
#' @return a matrix with reordered columns
#' @export
#'
#' @examples
#' xmlPath = system.file("extdata",
#'                       "apis-mellifera-queens-workers-drones.dw.xml",
#'                       package="IdentiFlyR")
#' idData = xml2gmLdaData(xmlPath)
#' p <- 19 # number of landmarks
#' k <- 2 # number of dimensions
#' reference = idData$reference
#' reference3D <- geomorph::arrayspecs(reference, p, k)
#' geomorph::plotAllSpecimens(reference3D, label=TRUE)
#' Bustamente2IdentiFly =
#' c(18, 17, 15, 14, 16, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 19)
#' reference = reorder2D(reference, Bustamente2IdentiFly)
#' reference3D <- geomorph::arrayspecs(reference, p, k)
#' geomorph::plotAllSpecimens(reference3D, label=TRUE)
reorder2D = function(inData, newOrder){

  if(!is.matrix(inData))
    inData = as.matrix(inData)
  if(!is.matrix(inData))
    stop("inData is not a matrix.")

  if ((ncol(inData)%%2) != 0)
    stop("Number of columns is not even.")
  p <- ncol(inData)/2 # number of landmarks
  k <- 2 # number of dimensions

  # create coordinates names used by IdentiFly
  xyNames <- c("x1", "y1")
  for (i in 2:p) {
    xyNames <- c(xyNames, paste0("x", i))
    xyNames <- c(xyNames, paste0("y", i))
  }

  # is newOrder a correct sequence
  sorted = newOrder[order(newOrder)]
  if(!all(sorted == seq(from = 1, to = p, by = 1)))
    stop("Incorrect format of newOrder vector.\n",
         "After sorting it should be equal to seq(from = 1, to = p, by = 1)\n",
         "where p is number of landmarks: ncol(inData)/2.")

  # are all column names present?
  if(!all(xyNames %in% colnames(inData)))
    stop("Column names of inData should be x1, y1, x2, y2, ...")
  # are column names unique?
  if(any(duplicated(colnames(inData))))
    stop("Columnis of inData shoudl have uique names.")

  xy = paste0("x", newOrder[1])
  xy = c(xy, paste0("y", newOrder[1]))
  reordered = matrix(inData[,xy], ncol=2)
  for (i in 2:length(newOrder)) {
    xy = paste0("x", newOrder[i])
    xy = c(xy, paste0("y", newOrder[i]))
    reordered = cbind(reordered, matrix(inData[,xy], ncol=2))
  }
  colnames(reordered) = xyNames
  rownames(reordered) = rownames(inData)

  return(reordered)
}
