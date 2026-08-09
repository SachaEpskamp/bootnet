ifElse <- function(statement,true,false){
    if (statement){
        return(true)
    } else {
        return(false)
    }
}

noDiag <- function(x){
    diag(x) <- 0
    return(x)
}

### function to bootstrap networks ###
# Input:
## data that can be bootstrapped
## a function to preprocess data into input for the network function
## A function that computes the network
## A function that extracts network, means and intercepts
##
## The function will automatically detect if your data is continuous or binary and run
## qgraph's EBICglasso or IsingFit appropriatly.

bootnet <- function(
        data, # Dataset
        nBoots = 1000, # Number of bootstrap samples.
        default = c("none", "EBICglasso", "ggmModSelect", "pcor","IsingFit","IsingSampler", "huge","adalasso","mgm","relimp","cor","TMFG","LoGo","SVAR_lavaan","ncvRegularize","nodeRegresIC"), # Default method to use. EBICglasso, IsingFit, concentration, some more....
        type = c("nonparametric","parametric","node","person","jackknife","case"), # Bootstrap method to use
        nCores = 1,
        statistics = c("edge","strength","outStrength","inStrength"),
        model = c("detect","GGM","Ising","graphicalVAR"), # Models to use for bootstrap method = parametric. Detect will use the default set and estimation function.
        fun,
        # prepFun, # Fun to produce the correlation or covariance matrix
        # prepArgs, # list with arguments for the correlation function
        # estFun, # function that results in a network
        # estArgs, # arguments sent to the graph estimation function (if missing automatically sample size is included)
        # graphFun, # set to identity if missing
        # graphArgs, # Set to null if missing
        # intFun, # Set to null if missing
        # intArgs, # Set to null if missing
        verbose = TRUE, # messages on what is being done?
        # construct = c("default","function","arguments"),
        labels, # if missing taken from colnames
        alpha = 1, # centrality alpha
        caseMin = 0.05, # minimum proportion to DROP
        caseMax = 0.75, # Maximum proportion to DROP
        caseN = 10,
        subNodes, # if type = "node", defaults to 2:(p-1)
        subCases,
        computeCentrality = TRUE,
        propBoot = 1, # M out of N
        # subsampleSize,
        replacement = TRUE,
        graph, # for parametric bootstrap
        sampleSize, # for parametric bootstrap
        intercepts, # for parametric bootstrap
        weighted,
        signed,
        directed,
        includeDiagonal = FALSE,
        communities,
        useCommunities,
        bridgeArgs=list(),
        library = .libPaths(),
        memorysaver = TRUE,
        # datatype = c("normal","graphicalVAR"), # Extracted from object or given
        ..., # Other arguments
        # edgeResample = FALSE # If true, only resample edges from original estimate
        # scaleAdjust = FALSE
        responses = c(0L, 1L), # Response encoding for parametric Ising bootstrap. Detected from the data when available.
        maxErrors = 10 # Maximum number of retries per bootstrap sample when estimation fails.
){
    construct <- "function"
    if (default[[1]]=="glasso") default <- "EBICglasso"

    # Check default (before match.arg, which does not list 'graphicalVAR'
    # as a valid choice and would otherwise mask this informative error):
    if (!missing(default) && identical(default[[1]], "graphicalVAR") && !is(data,"bootnetResult")){
        stop("default = 'graphicalVAR' only supported for output of estimateNetwork()")
    }

    default <- match.arg(default)

    # Check if statistics is all:
    if (any(statistics=="all")){
        if (missing(communities)){
            statistics <- c("intercept","edge","length","distance","closeness","betweenness","strength","expectedInfluence",
                            "outStrength","outExpectedInfluence","inStrength","inExpectedInfluence","rspbc","hybrid", "eigenvector")
        } else {
            statistics <- c("intercept","edge","length","distance","closeness","betweenness","strength","expectedInfluence",
                            "outStrength","outExpectedInfluence","inStrength","inExpectedInfluence","rspbc","hybrid", "eigenvector",
                            "bridgeStrength", "bridgeCloseness", "bridgeBetweenness","bridgeInDegree","bridgeOutDegree",
                            "bridgeExpectedInfluence")
        }

    } else {
        message(paste("Note: bootnet will store only the following statistics: ",paste0(statistics, collapse=", ")))
    }

    type <- match.arg(type)
    if (type == "case") type <- "person"
    model <- match.arg(model)

    # Check missing handling
    if (identical(list(...)[["missing"]], "stackedMI") && type != "parametric"){
      message("============================================================\n",
              "============================================================\n",
              "Combining multiple imputation with bootstrapping, while potentially providing the most robust estimation, can be computationally very demanding. It is strongly recommended to first test the procedure using a small number of bootstraps ('nBoot') and imputations ('nimp') to ensure that the estimation runs without errors and to get an impression of the expected runtime. Once verified, the full analysis should be executed on a machine that can run uninterrupted for an extended period, potentially even several days.",
              "============================================================\n",
              "============================================================\n")
    }

    # corMethod may be supplied directly (...) or stored in an estimateNetwork result:
    usedCorMethod <- list(...)[["corMethod"]]
    if (is.null(usedCorMethod) && !missing(data) && is(data, "bootnetResult")){
      usedCorMethod <- data$arguments$corMethod
    }
    if (identical(usedCorMethod, "cor_mantar") && type == "node"){
      stop("corMethod = 'cor_mantar' is not supported for node-wise bootstrapping. Please use a different correlation method or a different bootstrap type.")
    }

    # Check bridgeArgs:
    if (!missing(communities)){
        bridgeArgs$communities <- communities
    } else {
        bridgeArgs$communities <- communities <- NULL
    }
    if (!missing(useCommunities)){
        bridgeArgs$useCommunities <- useCommunities
    } else {
        bridgeArgs$useCommunities <- useCommunities <- "all"
    }

    # Set a NULL sampleResult:
    sampleResult <- NULL

    # datatype <- match.arg(datatype)

    # If data is bootnetResult, extract:

    # If data is missing, checks for parametric bootstrap:
    if (missing(data)){
        if (type != "parametric"){
            warning("'data' can only be missing if type = 'parametric'. Setting type = 'parametric' and performing parametric bootstrap instead.")
            type <- 'parametric'
        }

        if (missing(graph)){
            stop("'graph' may not be missing in parametric bootstrap when 'data' is missing.")
        }
        if (missing(sampleSize)){
            stop("'sampleSize' may not be missing in parametric bootstrap when 'data' is missing.")
        }


        N <- ncol(graph)
        Np <-  sampleSize
        datatype <- "normal"

        if (missing(intercepts)){
            intercepts <- rep(0, N)
        }

        if (!missing(data)){
            warning("'data' is ignored when using manual parametric bootstrap.")
            data <- NULL
        }
        manual <- TRUE
        dots <- list(...)
    } else {

        manual <- FALSE

        if (is(data,"bootnetResult")){

            # Check if thresholded:
            if (isTRUE(data$thresholded)){
                stop("Network has already been thresholded using bootstraps.")
            }

            # Check if bootInclude:
            if (isTRUE(data$bootInclude)){
                stop("Network is based on bootstrap include probabilities.")
            }

            sampleResult <- data

            default <- data$default
            inputCheck <- data$.input
            datatype <- data$datatype
            if (missing(labels)){
                labels <- data$labels
            }
            # prepFun <- data$input$prepFun
            # prepArgs <- data$input$prepArgs
            # estFun <- data$input$estFun
            # estArgs <- data$input$estArgs
            # graphFun <- data$input$graphFun
            # graphArgs <- data$input$graphArgs
            # intFun <- data$input$intFun
            # intArgs <- data$input$intArgs
            fun <- data$estimator
            dots <- data$arguments
            if (missing(weighted)){
                weighted <- data$weighted
            }
            if (missing(signed)){
                signed <- data$signed
            }
            if (missing(directed)){
                directed <- data$directed
            }

            N <- data$nNode
            Np <- data$nPerson
            data <- data$data


        } else {

            # directed:
            # Note: this branch is only reached for direct bootnet() calls
            # (not for bootnetResult input), so 'default' has passed match.arg()
            # above and can only be one of the choices listed in the 'default'
            # argument. "graphicalVAR" and "DAG" are therefore unreachable here
            # (a "graphicalVAR" default has already triggered the informative
            # stop() above; both are only reachable when a bootnetResult carrying
            # such a default is passed in, which is handled in the branch above).
            if (missing(directed)){
                if (default == "SVAR_lavaan"){
                    directed <- list(contemporaneous = TRUE, temporal = TRUE)
                } else if (default != "relimp"){
                    directed <- FALSE
                } else {
                    directed <- TRUE
                }
            }

            datatype <- "normal"
            dots <- list(...)
            N <- ncol(data)
            Np <- nrow(data)
            if (missing(fun)){
                fun <- NULL
            }

            # Check and remove any variable that is not ordered, integer or numeric:
            if (!manual){
                goodColumns <- sapply(data, function(x) is.numeric(x) | is.ordered(x) | is.integer(x))

                if (!all(goodColumns)){
                    if (verbose){
                        warning(paste0("Removing non-numeric columns: ",paste(which(!goodColumns),collapse="; ")))
                    }
                    data <- data[,goodColumns,drop=FALSE]
                }
            }

            #
            # inputCheck <- checkInput(
            #   default = default,
            #   fun = fun,
            #   prepFun = prepFun, # Fun to produce the correlation or covariance matrix
            #   prepArgs = prepArgs, # list with arguments for the correlation function
            #   estFun=estFun, # function that results in a network
            #   estArgs=estArgs, # arguments sent to the graph estimation function (if missing automatically sample size is included)
            #   graphFun=graphFun, # set to identity if missing
            #   graphArgs=graphArgs, # Set to null if missing
            #   intFun=intFun, # Set to null if missing
            #   intArgs=intArgs, # Set to null if missing
            #   sampleSize = Np,
            #   construct = construct,
            #   .dots = dots
            # )
            #

        }




    }

    # For graphicalVAR results, 'data' is the tsData-like list stored by
    # estimateNetwork and must contain the 'vars' field:
    if (datatype == "graphicalVAR" && (!is.list(data) || is.null(data$vars))){
        stop("graphicalVAR data object lacks 'vars' field.")
    }

    # subNodes and subCases:
    if (missing(subNodes)){
        if (datatype == "normal"){
            subNodes <- 2:(N-1)
        } else if (datatype == "graphicalVAR"){
            subNodes <- 2:(length(data$vars)-1)
        }
    }

    if (missing(subCases)){
        if (datatype == "normal"){
            subCases <- round((1-seq(caseMin,caseMax,length=caseN)) * Np)
        } else if (datatype == "graphicalVAR"){
            subCases <- round((1-seq(caseMin,caseMax,length=caseN)) * nrow(data$data_c))
        }
    }


    inputCheck <- checkInput(
        default = default,
        fun = fun,
        # prepFun = prepFun, # Fun to produce the correlation or covariance matrix
        # prepArgs = prepArgs, # list with arguments for the correlation function
        # estFun=estFun, # function that results in a network
        # estArgs=estArgs, # arguments sent to the graph estimation function (if missing automatically sample size is included)
        # graphFun=graphFun, # set to identity if missing
        # graphArgs=graphArgs, # Set to null if missing
        # intFun=intFun, # Set to null if missing
        # intArgs=intArgs, # Set to null if missing
        # sampleSize = Np,
        # construct = construct,
        .dots = dots
    )

    # Weighted and signed defaults
    if (missing(weighted)){
        weighted <- TRUE
    }
    if (missing(signed)){
        signed <- TRUE
    }
    if (missing(directed)){
        if (!default %in% c("graphicalVAR","relimp","DAG")) directed <- FALSE
    }


    if (type == "jackknife"){
        message("Jacknife overwrites nBoot to sample size")
        nBoots <- Np
    }


    if (type == "node" & N < 3){
        stop("Node-wise bootstrapping requires at least three nodes.")
    }

    # First test if data is a data frame:
    if (datatype == "normal" && !manual && !(is.data.frame(data) || is.matrix(data))){
        stop("'data' argument must be a data frame")
    }

    # If matrix coerce to data frame:
    if (!manual && is.matrix(data)){
        data <- as.data.frame(data)
    }

    if (missing(labels)){
        if (manual){
            labels <- colnames(graph)
            if (is.null(labels)){
                labels <- seq_len(ncol(graph))
            }
        } else {
            labels <- colnames(data)
            if (is.null(labels)){
                labels <- seq_len(ncol(data))
            }
        }


    }



    ## For parametric bootstrap, detect model
    if (type == "parametric" & model == "detect"){
        if (manual){
            stop("'model' must be set in parametric bootstrap without 'data'.")
        }

        if (default == "graphicalVAR") {
            model <- "graphicalVAR"
        } else if (default != "none"){
            model <- ifelse(grepl("ising",default,ignore.case=TRUE),"Ising","GGM")
        } else {
            stop("'none' default set not supported for graphicalVAR data.")
            # model <- ifelse(any(grepl("ising",deparse(estFun),ignore.case=TRUE)),"Ising","GGM")
        }
        message(paste0("model set to '",model,"'"))
    }

    # Estimate sample result:
    # Check the input:


    if (!manual)
    {


        if (is.null(sampleResult)){
            if (verbose){
                message("Estimating sample network...")
            }

            sampleResult <- estimateNetwork(data,
                                            default = default,
                                            fun = inputCheck$estimator,
                                            .dots = inputCheck$arguments,
                                            labels = labels,
                                            verbose = verbose,
                                            weighted = weighted,
                                            signed = signed,
                                            .input = inputCheck,
                                            datatype = datatype,
                                            directed = directed)
        }



    } else {

        sampleResult <- list(
            graph = graph,
            intercepts = intercepts,
            labels = labels,
            nNode = N,
            nPerson = Np,
            estimator = inputCheck$estimator,
            arguments = inputCheck$arguments,
            default = default,
            weighted = weighted,
            signed = signed
        )
        class(sampleResult) <- c("bootnetResult", "list")

    }

    # Extract arguments:
    # default <- sampleResult$input$default
    # prepFun <- sampleResult$input$prepFun
    # prepArgs <- sampleResult$input$prepArgs
    # estFun <- sampleResult$input$estFun
    # estArgs <- sampleResult$input$estArgs
    # graphFun <- sampleResult$input$graphFun
    # graphArgs <- sampleResult$input$graphArgs
    # intFun <- sampleResult$input$intFun
    # intArgs <- sampleResult$input$intArgs


    # if (!isSymmetric(as.matrix(sampleResult[['graph']]))){
    #   stop("bootnet does not support directed graphs")
    # }

    # Parametric bootstrap checks (run once, before the bootstrap loops):
    if (type == "parametric"){

        # Detect the Ising response encoding from the data (e.g., -1/+1 instead of
        # 0/1). Estimators such as bootnet_IsingFit transform the estimated network
        # back to the original encoding, so parametric bootstrap samples must be
        # drawn using that same encoding:
        if (model == "Ising" && !manual && !is.null(data)){
            enc <- sort(unique(unlist(data)))
            if (length(enc) == 2 && !identical(as.numeric(enc), c(0, 1))){
                responses <- enc
            }
        }

        # The GGM parametric bootstrap treats the graph as a partial-correlation
        # network; correlation networks (default = "cor", or "TMFG" unless run with
        # graphType = "pcor") cannot be used:
        if (model == "GGM" && !is.null(sampleResult$default) &&
            sampleResult$default %in% c("cor","TMFG") &&
            !(sampleResult$default == "TMFG" && identical(sampleResult$arguments$graphType, "pcor"))){
            stop("Parametric bootstrap with model = 'GGM' requires a partial-correlation network; default = '",
                 sampleResult$default, "' estimates a correlation network.")
        }
    }

    #   ### Observation-wise bootstrapping!
    #   if (type == "observation"){
    # Bootstrap results:
    totalRetries <- 0
    if (nCores == 1){
        bootResults <- vector("list", nBoots)

        if (verbose){
            message("Bootstrapping...")
            pb <- txtProgressBar(0,nBoots,style = 3)
        }

        for (b in seq_len(nBoots)){

            tryLimit <- maxErrors
            tryCount <- 0
            repeat{

                if (! type %in% c("node","person")){
                    nNode <- N
                    inSample <- seq_len(N)

                    if (type == "jackknife"){
                        if (datatype == "normal"){
                            bootData <- data[-b,,drop=FALSE]
                        } else {
                            bootData <- data
                            bootData$data_c <- bootData$data_c[-b,,drop=FALSE]
                            bootData$data_l <- bootData$data_l[-b,,drop=FALSE]
                        }

                        nPerson <- Np - 1
                    } else if (type == "parametric"){
                        nPerson <- Np
                        if (model == "Ising"){
                            if (identical(as.numeric(responses), c(0, 1))){
                                # Default 0/1 encoding; call kept identical to earlier versions:
                                bootData <- IsingSampler(round(propBoot*Np), noDiag(sampleResult$graph), sampleResult$intercepts)
                            } else {
                                bootData <- IsingSampler(round(propBoot*Np), noDiag(sampleResult$graph), sampleResult$intercepts, responses = responses)
                            }

                        } else if (model == "GGM") {
                            g <- -sampleResult$graph
                            diag(g) <- 1
                            bootData <- mvtnorm::rmvnorm(round(propBoot*Np), sigma = corpcor::pseudoinverse(g))
                            # Simulated data only contains the network variables; name the
                            # columns after them and drop any auxiliary variables (used for
                            # missing-data handling with corMethod = "cor_mantar") from the
                            # estimation arguments:
                            colnames(bootData) <- sampleResult$labels
                            inputCheck$arguments$corArgs$auxiliary_vars <- inputCheck$arguments$auxiliary_vars <- NULL

                        } else if (model == "graphicalVAR"){

                            stop("model = 'graphicalVAR' not yet supported")


                        } else stop(paste0("Model '",model,"' not supported."))

                    } else {
                        nPerson <- Np

                        if (datatype == "normal"){
                            bootData <- data[sample(seq_len(Np), round(propBoot*Np), replace=replacement), ]
                        } else {
                            bootData <- data
                            bootSample <- sample(seq_len(Np), round(propBoot*Np), replace=replacement)
                            bootData$data_c <- bootData$data_c[bootSample,]
                            bootData$data_l <- bootData$data_l[bootSample,]
                        }

                    }

                } else if (type == "node") {

                    # Nodewise
                    nPerson <- Np
                    nNode <- sample(subNodes,1)
                    inSample <- sort(sample(seq_len(N),nNode))
                    if (datatype == "normal"){
                        bootData <- data[,inSample, drop=FALSE]
                    } else if (datatype == "graphicalVAR") {
                        bootData <- data
                        bootData$data_c <- bootData$data_c[,data$vars[inSample], drop = FALSE]
                        # Keep the intercept column ("1") and the lag columns
                        # (named "<var>_lag<k>") of the sampled variables only,
                        # preserving the original column order:
                        keep <- names(data$data_l) == "1" |
                            sub("_lag[0-9]+$", "", names(data$data_l)) %in% data$vars[inSample]
                        bootData$data_l <- bootData$data_l[, keep, drop = FALSE]
                        # graphicalVAR::graphicalVAR() uses the 'vars' field to
                        # locate the lag-1 columns, so subset it as well:
                        bootData$vars <- data$vars[inSample]
                    }

                } else {
                    # Personwise:
                    if (length(subCases) == 1){
                        nPerson <- subCases
                    } else {
                        nPerson <- sample(subCases,1)
                    }

                    inSample <- 1:N
                    persSample <- sort(sample(seq_len(Np),nPerson))
                    if (datatype == "normal"){
                        bootData <- data[persSample,, drop=FALSE]
                    } else if (datatype == "graphicalVAR") {
                        bootData <- data
                        bootData$data_c <- bootData$data_c[persSample,, drop = FALSE]
                        bootData$data_l <- bootData$data_l[persSample,, drop = FALSE]
                    }
                }

                # Some checks to remove progress bars:
                # if (!missing(prepFun)){
                #   # EBICglasso:
                #   if (!missing(prepArgs) & is.list(prepArgs) & identical(prepFun,qgraph::cor_auto)){
                #     prepArgs$verbose <- FALSE
                #   }
                # }
                #
                res <- suppressWarnings(try({
                    # estimateNetwork(bootData,
                    #                 default = default,
                    #                 fun = fun,
                    #                 prepFun = prepFun, # Fun to produce the correlation or covariance matrix
                    #                 prepArgs = prepArgs, # list with arguments for the correlation function
                    #                 estFun = estFun, # function that results in a network
                    #                 estArgs = estArgs, # arguments sent to the graph estimation function (if missing automatically sample size is included)
                    #                 graphFun = graphFun, # set to identity if missing
                    #                 graphArgs = graphArgs, # Set to null if missing
                    #                 intFun = intFun, # Set to null if missing
                    #                 intArgs = intArgs, # Set to null if missing
                    #                 labels = labels[inSample],
                    #                 verbose = FALSE,
                    #                 construct = construct)
                    #

                    estimateNetwork(bootData,
                                    default = default,
                                    fun = inputCheck$estimator,
                                    .dots = inputCheck$arguments,
                                    labels = labels[inSample],
                                    verbose = FALSE,
                                    weighted = weighted,
                                    signed = signed,
                                    .input = inputCheck,
                                    memorysaver = memorysaver,
                                    directed = directed)

                }, silent = TRUE))
                if (is(res, "try-error")){

                    if (tryCount == tryLimit) {
                        cond <- attr(res, "condition")
                        stop("Maximum number of retries reached in bootstrap ", b,
                             ". Last estimation error: ",
                             if (is.null(cond)) "unknown error" else conditionMessage(cond))
                    }

                    # warning("Error in bootstrap; retrying")
                    tryCount <- tryCount + 1
                    totalRetries <- totalRetries + 1
                } else {
                    break
                }

            }

            bootResults[[b]] <- res

            if (verbose){
                setTxtProgressBar(pb, b)
            }
        }
        if (verbose){
            close(pb)
        }
    } else {
        if (verbose){
            message("Bootstrapping...")
        }

        if (Sys.getenv("RSTUDIO") == "1" && !nzchar(Sys.getenv("RSTUDIO_TERM")) &&
            Sys.info()["sysname"] == "Darwin" && gsub("\\..*","",getRversion()) == "4") {
            setupStrategy <- "sequential"
        } else {
            setupStrategy <- "parallel"
        }

        if (nCores < 2){
            stop("nCores must be >= 2 to use parallel computation")
        }
        nClust <- nCores
        cl <- makeCluster(nClust, type = "PSOCK", setup_strategy = setupStrategy)
        on.exit(stopCluster(cl), add = TRUE)

        # IF graph or data is missing, dummy graph:
        if (missing(graph)){
            graph <- matrix(0,N,N)
        }
        if (missing(data)){
            data <- matrix(0,Np,N)
        }
        if (missing(intercepts)){
            intercepts <- rep(0,N)
        }
        if (missing(sampleSize)){
            sampleSize <- Np
        }

        # Needed arguments to be excluded:
        excl <- c("prepFun", "prepArgs", "estFun", "estArgs", "graphFun",
                  "graphArgs", "intFun", "intArgs", "fun")

        clusterExport(cl, ls()[!ls()%in%c(excl,"cl")], envir = environment())
        # clusterExport(cl, export, envir = environment())


        # Run loop:
        bootResults <- pblapply(seq_len(nBoots), function(b){
            # Set library:
            .libPaths(library)

            tryLimit <- maxErrors
            tryCount <- 0
            repeat{

                if (! type %in% c("node","person")){
                    nNode <- N
                    inSample <- seq_len(N)

                    if (type == "jackknife"){
                        if (datatype == "normal"){
                            bootData <- data[-b,,drop=FALSE]
                        } else {
                            bootData <- data
                            bootData$data_c <- bootData$data_c[-b,,drop=FALSE]
                            bootData$data_l <- bootData$data_l[-b,,drop=FALSE]
                        }

                        nPerson <- Np - 1
                    } else if (type == "parametric"){
                        nPerson <- Np
                        if (model == "Ising"){
                            if (identical(as.numeric(responses), c(0, 1))){
                                # Default 0/1 encoding; call kept identical to earlier versions:
                                bootData <- IsingSampler(round(propBoot*Np), noDiag(sampleResult$graph), sampleResult$intercepts)
                            } else {
                                bootData <- IsingSampler(round(propBoot*Np), noDiag(sampleResult$graph), sampleResult$intercepts, responses = responses)
                            }

                        } else if (model == "GGM") {
                            g <- -sampleResult$graph
                            diag(g) <- 1
                            bootData <- mvtnorm::rmvnorm(round(propBoot*Np), sigma = corpcor::pseudoinverse(g))
                            # Simulated data only contains the network variables; name the
                            # columns after them and drop any auxiliary variables (used for
                            # missing-data handling with corMethod = "cor_mantar") from the
                            # estimation arguments:
                            colnames(bootData) <- sampleResult$labels
                            inputCheck$arguments$corArgs$auxiliary_vars <- inputCheck$arguments$auxiliary_vars <- NULL

                        } else if (model == "graphicalVAR"){

                            stop("model = 'graphicalVAR' not yet supported")


                        } else stop(paste0("Model '",model,"' not supported."))

                    } else {
                        nPerson <- Np

                        if (datatype == "normal"){
                            bootData <- data[sample(seq_len(Np), round(propBoot*Np), replace=replacement), ]
                        } else {
                            bootData <- data
                            bootSample <- sample(seq_len(Np), round(propBoot*Np), replace=replacement)
                            bootData$data_c <- bootData$data_c[bootSample,]
                            bootData$data_l <- bootData$data_l[bootSample,]
                        }

                    }

                } else if (type == "node") {

                    # Nodewise
                    nPerson <- Np
                    nNode <- sample(subNodes,1)
                    inSample <- sort(sample(seq_len(N),nNode))
                    if (datatype == "normal"){
                        bootData <- data[,inSample, drop=FALSE]
                    } else if (datatype == "graphicalVAR") {
                        bootData <- data
                        bootData$data_c <- bootData$data_c[,data$vars[inSample], drop = FALSE]
                        # Keep the intercept column ("1") and the lag columns
                        # (named "<var>_lag<k>") of the sampled variables only,
                        # preserving the original column order:
                        keep <- names(data$data_l) == "1" |
                            sub("_lag[0-9]+$", "", names(data$data_l)) %in% data$vars[inSample]
                        bootData$data_l <- bootData$data_l[, keep, drop = FALSE]
                        # graphicalVAR::graphicalVAR() uses the 'vars' field to
                        # locate the lag-1 columns, so subset it as well:
                        bootData$vars <- data$vars[inSample]
                    }

                } else {
                    # Personwise:
                    if (length(subCases) == 1){
                        nPerson <- subCases
                    } else {
                        nPerson <- sample(subCases,1)
                    }
                    inSample <- 1:N
                    persSample <- sort(sample(seq_len(Np),nPerson))
                    if (datatype == "normal"){
                        bootData <- data[persSample,, drop=FALSE]
                    } else if (datatype == "graphicalVAR") {
                        bootData <- data
                        bootData$data_c <- bootData$data_c[persSample,, drop = FALSE]
                        bootData$data_l <- bootData$data_l[persSample,, drop = FALSE]
                    }
                }

                # Some checks to remove progress bars:
                # if (!missing(prepFun)){
                #   # EBICglasso:
                #   if (!missing(prepArgs) & is.list(prepArgs) & identical(prepFun,qgraph::cor_auto)){
                #     prepArgs$verbose <- FALSE
                #   }
                # }

                res <- suppressWarnings(try({
                    # estimateNetwork(bootData,
                    #                 default = default,
                    #                 fun = fun,
                    #                 prepFun = prepFun, # Fun to produce the correlation or covariance matrix
                    #                 prepArgs = prepArgs, # list with arguments for the correlation function
                    #                 estFun = estFun, # function that results in a network
                    #                 estArgs = estArgs, # arguments sent to the graph estimation function (if missing automatically sample size is included)
                    #                 graphFun = graphFun, # set to identity if missing
                    #                 graphArgs = graphArgs, # Set to null if missing
                    #                 intFun = intFun, # Set to null if missing
                    #                 intArgs = intArgs, # Set to null if missing
                    #                 labels = labels[inSample],
                    #                 verbose = FALSE,
                    #                 construct = construct)
                    #

                    estimateNetwork(bootData,
                                    default = default,
                                    fun = inputCheck$estimator,
                                    .dots = inputCheck$arguments,
                                    labels = labels[inSample],
                                    verbose = FALSE,
                                    weighted = weighted,
                                    signed = signed,
                                    .input = inputCheck,
                                    memorysaver = memorysaver,
                                    directed = directed)

                }, silent = TRUE))
                if (is(res, "try-error")){

                    if (tryCount == tryLimit) {
                        cond <- attr(res, "condition")
                        stop("Maximum number of retries reached in bootstrap ", b,
                             ". Last estimation error: ",
                             if (is.null(cond)) "unknown error" else conditionMessage(cond))
                    }

                    # warning("Error in bootstrap; retrying")
                    tryCount <- tryCount + 1
                } else {
                    break
                }

            }

            # Wrap the result together with the retry count; unwrapped directly
            # after the pblapply call below so downstream code sees the same
            # structure as before:
            return(list(res = res, tries = tryCount))
        }, cl = cl)

        totalRetries <- sum(vapply(bootResults, function(o) o$tries, numeric(1)))
        bootResults <- lapply(bootResults, "[[", "res")
    }

    if (totalRetries > 0){
        warning(sprintf("%d bootstrap estimation(s) failed and were resampled.", totalRetries))
    }


    #   if (edgeResample){
    #     bootGraphs <- do.call(abind::abind,c(lapply(bootResults,'[[','graph'),along=3))
    #
    #     sampleDistribution <- sort(sampleGraph[upper.tri(sampleGraph,diag=FALSE)])
    #     for (b in seq_along(bootResults)){
    #       bootEdges <- bootResults[[b]]$graph[upper.tri(bootResults[[b]]$graph,diag=FALSE)]
    #       bootRank <- order(order(bootEdges))
    #       bootResults[[b]]$graph[upper.tri(bootResults[[b]]$graph,diag=FALSE)] <- sampleDistribution[bootRank]
    #       bootResults[[b]]$graph[lower.tri(bootResults[[b]]$graph,diag=FALSE)] <- t(bootResults[[b]]$graph)[lower.tri(bootResults[[b]]$graph,diag=FALSE)]
    #     }
    #
    #   }

    ### Compute the full parameter table!!
    if (verbose){
        message("Computing statistics...")
    }
    statTableOrig <- statTable(sampleResult,  name = "sample", alpha = alpha, computeCentrality = computeCentrality,statistics=statistics, directed=directed, includeDiagonal=includeDiagonal, bridgeArgs=bridgeArgs)

    if (nCores == 1){
        if (verbose){
            pb <- txtProgressBar(0,nBoots,style = 3)
        }
        statTableBoots <- vector("list", nBoots)
        for (b in seq_len(nBoots)){
            statTableBoots[[b]] <- statTable(bootResults[[b]], name = paste("boot",b), alpha = alpha, computeCentrality = computeCentrality, statistics=statistics, directed=directed,  bridgeArgs=bridgeArgs, includeDiagonal=includeDiagonal)
            if (verbose){
                setTxtProgressBar(pb, b)
            }
        }
        if (verbose){
            close(pb)
        }
    }  else {
        statTableBoots <- pblapply(seq_len(nBoots),function(b){
            # Set library:
            .libPaths(library)

            statTable(bootResults[[b]], name = paste("boot",b), alpha = alpha, computeCentrality = computeCentrality, statistics=statistics, directed=directed, bridgeArgs=bridgeArgs, includeDiagonal=includeDiagonal)
        }, cl = cl)
    }


    # Ordereing by node name to make nice paths:
    Result <- list(
        sampleTable = ungroup(statTableOrig),
        bootTable =  ungroup(dplyr::bind_rows(statTableBoots)),
        sample = sampleResult,
        boots = bootResults,
        type = type,
        sampleSize = Np)

    class(Result) <- "bootnet"

    return(Result)
    #   } else {
    #
    #     ### Nodewise bootstrapping!
    #
    #     # Bootstrap results:
    #     bootResults <- vector("list", nBoots)
    #
    #     # Original centrality:
    #     origCentrality <- centrality(sampleResult$graph)
    #
    #     # Setup the bootstrap table
    #     N <- ncol(data)
    #     simResults <- data.frame(id = seq_len(nBoots), nNodes = sample(nNodes,nBoots,TRUE))
    #     simResults[c("corStrength","corBetweenness","corCloseness","corSPL")] <- NA
    #     Strength <- Closeness <- Betweenness <- matrix(NA, nrow(simResults), N)
    #     colnames(Strength) <- colnames(Closeness) <- colnames(Betweenness) <- labels
    #
    #
    #     if (verbose){
    #       message("Bootstrapping...")
    #       pb <- txtProgressBar(0,nBoots,style = 3)
    #     }
    #
    #
    #     for (b in seq_len(nBoots)){
    #       nNodes <- simResults$nNodes[b]
    #       inSample <- sort(sample(seq_len(N),nNodes))
    #       bootData <- data[,inSample, drop=FALSE]
    #       res <- estimateNetwork(bootData, prepFun, prepArgs, estFun, estArgs)
    #       bootResults[[b]] <- list(
    #         graph = do.call(graphFun,c(list(res), graphArgs)),
    #         intercepts = do.call(intFun,c(list(res), intArgs)),
    #         results = res,
    #         labels = labels
    #       )
    #
    #       class(bootResults[[b]]) <- c("bootnetResult", "list")
    #
    #       if (verbose){
    #         setTxtProgressBar(pb, b)
    #       }
    #     }
    #
    #     if (verbose){
    #       close(pb)
    #     }
    #
    #     browser()
    #
    #
    #       simCentrality <- centrality(bootResults[[b]]$graph)
    #       simResults$corStrength[b] <- cor(origCentrality$OutDegree[inSample], simCentrality$OutDegree)
    #       simResults$corBetweenness[b] <- cor(origCentrality$Betweenness[inSample], simCentrality$Betweenness)
    #       simResults$corCloseness[b] <- cor(origCentrality$Closeness[inSample], simCentrality$Closeness)
    #       simResults$corSPL[b] <- cor(origCentrality$ShortestPathLengths[inSample,inSample][upper.tri(origCentrality$ShortestPathLengths[inSample,inSample], diag=FALSE)], simCentrality$ShortestPathLengths[upper.tri(simCentrality$ShortestPathLengths, diag=FALSE)])
    #
    #       Strength[b,inSample] <- simCentrality$OutDegree
    #       Closeness[b,inSample] <- simCentrality$Closeness
    #       Betweenness[b, inSample] <- simCentrality$Betweenness
    #
    #
    #
    #
    #     browser()
    #
    #   }
}
