########################################################################################
## GLLVM fourth corner model, with estimation done via Laplace and Variational approximation using TMB-package
## Original author: Jenni Niku
##########################################################################################
trait.TMB <- function(
      y, X = NULL, xr = matrix(0), TR=NULL, formula = NULL, num.lv = 2, family = "poisson", num.lv.cor = 0, corWithinLV = FALSE, LVgroups = NULL,
      Lambda.struc = "unstructured", Ab.struct = "blockdiagonal", Ab.struct.rank = NULL, Ar.struc = "diagonal", row.eff = FALSE, reltol = 1e-6,
      maxit = 3000, max.iter = 200, start.lvs = NULL, offset = NULL, trace = FALSE, optimizer.trace = 0, xbSparse = FALSE,
      link = "logit", n.init = 1, n.init.max = 10, start.params = NULL, start0 = FALSE, optimizer = "optim", dr = matrix(0), proptoMats = list(list(matrix(0))), csR = matrix(0), trmsize = matrix(0), dLV = NULL, cstruc = "diag", cstruclv  = "diag", dist = list(matrix(0)), distLV = matrix(0), scalmax = 10, MaternKappa = 1.5,
      starting.val = "res", method = "VA", randomX = NULL, RElist = list(Zt = matrix(0)), Power = 1.5, diag.iter = 1, Ab.diag.iter = 0,colMat = NULL, nn.colMat = NULL, colMat.approx = "NNGP", colMat.rho.struct = "single",
      Lambda.start = c(0.2, 0.5), jitter.var = 0, jitter.var.br = 0, yXT = NULL, scale.X = FALSE, randomX.start = "zero", beta0com = FALSE, rangeP = NULL, zetacutoff = NULL,
      zeta.struc = "species", quad.start = 0.01, start.struc = "LV", quadratic = FALSE, optim.method = "BFGS", disp.group = NULL, NN = matrix(0), setMap = NULL, Ntrials = matrix(1), start.optimizer = "nlminb", start.optim.method = "BFGS") {
  if(is.null(X) && !is.null(TR)) stop("Unable to fit a model that includes only trait covariates")
  
  n <- nu <- dim(y)[1]; 
  p <- dim(y)[2];
  xbD <- matrix(0); xbSp <- as(matrix(0), "TsparseMatrix")
  p_betaH =  sum(family %in% c("betaH"))/2
  
  if(length(family)==1) family <- rep(family, p)
  # if(!is.null(start.params)) starting.val <- "zero"

  if(all(cstruc == "diag"))Ar.struc = "diagonal"
  if(is.null(colMat) && !(Ab.struct %in% c("diagonal","blockdiagonal")))Ab.struct <- "blockdiagonal"
  if(xbSparse && !Ab.struct %in% c("diagonal", "blockdiagonal", "MNdiagonal", "MNunstructured"))
    stop("'xbSparse = TRUE' is only available for Ab.struct 'diagonal', 'blockdiagonal', 'MNdiagonal' or 'MNunstructured'.")
  
  objrFinal <- optrFinal <- NULL
  
  cstrucn = 0
  for (i in 1:length(cstruc)) {
    cstrucn[i] = switch(cstruc[i], "ustruc" = -1, "diag" = 0, "corAR1" = 1, "corExp" = 2, "corCS" = 3, "corMatern" = 4, "propto" = 5, 
                        "proptoustruc" = 6, "corAR1ustruc" = 7, "corExpustruc" = 8, "corCSustruc" = 9, "corMaternustruc" = 10)
  }
  # calculate log determinants
  if(any(cstruc %in% c("propto", "proptoustruc"))){
    for(i in 1:length(proptoMats)){
      if(!is.list(proptoMats[[i]])){
        proptoMats[[i]] <- list(proptoMats[[i]])
      }
      if(is.list(proptoMats[[i]]) && length(proptoMats[[i]])<2){
        proptoMats[[i]][[2]]<- as.matrix(-determinant(proptoMats[[i]][[1]])$modulus)
      }
    }
  }
  cstruclvn = switch(cstruclv, "ustruc" = 0 ,"diag" = 0, "corAR1" = 1, "corExp" = 2, "corCS" = 3, "corMatern" = 4)
  
  term <- NULL
  times = 1
  if(is.null(disp.group)) disp.group <- 1:NCOL(y)
  if(any(family %in% c("binomial","ZIB", "ZNIB", "beta.binomial")) && (length(Ntrials) != 1 && length(Ntrials) != p && !all.equal(dim(Ntrials), dim(y)))){
    stop("Supplied Ntrials is of the wrong length, should be of length 1 or the number of columns in y.")
  } else if(any(family %in% c("binomial","ZIB", "ZNIB", "beta.binomial")) && length(Ntrials) == 1){
    Ntrials <- matrix(Ntrials, n, p)
  }else if((any(family %in% c("binomial","ZIB", "ZNIB", "beta.binomial")) && length(Ntrials) == p)){
    Ntrials <- matrix(Ntrials, n, p, byrow = TRUE)
  }
  
  # Structure for row effects
  model = 1
  # if(rstruc==0){ # No structure
  #   dr <- diag(n)
  # }
  if(num.lv.cor==0 || is.null(dLV)){ # No structure
    dLV <- as(matrix(0), "TsparseMatrix")
  }
  
  Astruc = 0;
  scaledc = 0;
  rho.lv =NULL
  rho.sp.start = 0.5
  
  if(nrow(dr)==n){
    # distance matrix checks
    if(any(grepl("corExp",cstruc)|grepl("corMatern",cstruc))){
      if(length(dist)!=sum(grepl("corExp",cstruc)|grepl("corMatern",cstruc))){
        stop("Number of provided distance matrices should equal the number of spatially structured row effects.")
      }else{
        if(!all(unlist(lapply(dist, nrow))==trmsize[2,grepl("corExp",cstruc)|grepl("corMatern",cstruc)])){
          stop("Number of rows in 'dist' matrices should be the same as number of units in the corresponding spatial row effect.")
        }
      }
    }
    if(any(grepl("corExp",cstruc)|grepl("corMatern",cstruc))) {
      if(is.null(rangeP)) {
        rangeP = AD1 = unlist(mapply("/", lapply(mapply('-', lapply(dist,function(x)apply(x,2,max)), lapply(dist,function(x)apply(x,2,min)), SIMPLIFY = FALSE), mean), scalmax, SIMPLIFY = FALSE))
      } else {
        if(length(rangeP) >1 && length(rangeP) != sum(grepl("corExp",cstruc)|grepl("corMatern",cstruc))){
          stop("The length of rangeP should be equal to the number of correlated structured row effects, or of length one.")
        }else if(length(rangeP)==1){
          rangeP = AD1 <- rep(rangeP,sum(grepl("corExp",cstruc)|grepl("corMatern",cstruc)))
        }else if(length(rangeP) == sum(grepl("corExp",cstruc)|grepl("corMatern",cstruc))){
          AD1 = rangeP
        }
      }
      scaledc = lapply(AD1, log)
      # AD1 = pmax(apply(as.matrix(dist),2,function(x) min(dist(unique(x), diag = FALSE))),1)
      # md = min(dist(as.matrix(dist)%*%diag(1/(AD1), length(AD1)), diag = FALSE))/2
      # if(md>5) AD1 = AD1*md
      # scaledc = log(AD1)
      # if(!is.null(setMap$scaledc)) {
      #   if( (length(setMap$scaledc)!= NCOL(dist))) stop("setMap$scaledc must be a numeric vector and have length that is same as the number of columns in 'dist'.")
      #   scaledc[is.na(setMap$scaledc)]=0
      # }
    }
    # Ar.struc <- ifelse(nr==1, "diagonal", Ar.struc)
  }else{
    dr <- as(matrix(0), "TsparseMatrix")  
    # dimnames(dr) <- list(rep("site", n), rep("site", n))
    # colnames(trmsize) = "site"
  }
  
  if(num.lv.cor > 0){#rstruc
    distLV <- as.matrix(distLV)
    if(is.null(dLV)) stop("Define structure for LVs'.")
    # LVs correlated within groups
    if(is.null(dLV)) stop("Define structure for LVs.")
    nu <- dim(dLV)[2]
    times <- n/nu#dim(dLV)[1]
    if(corWithinLV) {times = LVgroups$times}
    if((cstruclvn == 2) | (cstruclvn == 4)) {
      if(corWithinLV){
        if(is.null(distLV))
          distLV=matrix(unlist(sapply(times, function(x) 1:x)))
        if(NROW(distLV)!=dim(dLV)[2])
          stop("Number of rows in 'distLV' should be same as number of units when corWithinLV = TRUE")
      } else {
        if(is.null(distLV))
          distLV=matrix(1:nu)
        if(NROW(distLV)!=nu)
          stop("Number of rows in 'distLV' should be same as maximum number of groups when corWithinLV = FALSE")
      }
      if(is.null(rangeP)) {
        rangeP = AD1 = (apply(as.matrix(distLV),2,max)-apply(as.matrix(distLV),2,min))/scalmax
      } else {
        AD1 = rep(rangeP, ncol(distLV))[1:ncol(distLV)]
      }
      scaledc<-log(AD1)
    }
    
    rho_lvc<- matrix(rep(0, num.lv.cor))
    if(Lambda.struc == "unstructured") {Astruc=1}
    if(Lambda.struc == "bdNN") {Astruc=2}
    if(Lambda.struc %in% c("diagU","UNN","UU")) {
      if(num.lv.cor>1){
        if(Lambda.struc == "UU") {Astruc=3; }#Lambda.struc = "unstructured"}
        if(Lambda.struc == "UNN" && num.lv.cor>0) {Astruc=4; Lambda.struc = "bdNN"}
        if(Lambda.struc == "diagU" && num.lv.cor>0) {Astruc=5; Lambda.struc = "diagonal"}
      } else {
        if(Lambda.struc == "UU") {Astruc=1; }#Lambda.struc = "unstructured"}
        if(Lambda.struc == "UNN" && num.lv.cor>0) {Astruc=2; Lambda.struc = "bdNN"}
        if(Lambda.struc == "diagU" && num.lv.cor>0) {Astruc=0; Lambda.struc = "diagonal"}
      }
    }
  }
  
  y <- as.data.frame(y)
  formula1 <- formula
  # if(method=="VA" && (family =="binomial")){ link <- "probit"}
  jitter.var.r <- 0
  if(length(jitter.var)>1){ 
    jitter.var.r <- jitter.var[2]
    jitter.var <- jitter.var[1]
  }
  
  if(NCOL(X) < 1) stop("No covariates in the model, fit the model using gllvm(y,family = ...)")
  
  # change categorical variables to dummy variables
  num.X <- 0
  X.new <- NULL
  if(!is.null(X)) {
    num.X <- dim(X)[2]
    for (i in 1:num.X) {
      if(!is.factor(X[,i]) && !is.character(X[,i])) {
        if(length(unique(X[,i]))>2){ Xi <- scale(X[,i], scale = scale.X, center = scale.X) } else { Xi <- X[,i] }
        X[,i] <- Xi
        X.new <- cbind(X.new,Xi); if(!is.null(colnames(X)[i])) colnames(X.new)[dim(X.new)[2]] <- colnames(X)[i]
      } else {
        dum <- model.matrix( ~ X[,i]-1)
        dum <- as.matrix(dum[, !(colnames(dum) %in% c("(Intercept)"))])
        # colnames(dum) <- paste(colnames(X)[i], levels(X[,i])[ - 1], sep = "")
        colnames(dum) <- paste(colnames(X)[i], levels(as.factor(X[,i])), sep = "")
        X.new <- cbind(X.new, dum)
      }
    }
    X.new <- data.frame(X.new);
  }
  
  num.T <- 0
  T.new <- NULL
  if(!is.null(TR)) {
    num.T <- dim(TR)[2]
    T.new <- matrix(0, p, 0)
    if(num.T > 0){
      for (i in 1 : num.T) {
        #if(!is.factor(TR[,i])  && length(unique(TR[,i])) > 2) { #!!!
        if(is.numeric(TR[,i])  && length(unique(TR[,i])) > 2) {
          TR[,i] <- scale(TR[,i])
          T.new <- cbind(T.new,scale(TR[,i], scale = scale.X, center = scale.X)); colnames(T.new)[dim(T.new)[2]] <- colnames(TR)[i]
        } else {
          if(!is.factor(TR[,i])) TR[,i] <- factor(TR[,i]) #!!!
          dum <- model.matrix(~TR[,i]-1)
          colnames(dum) <- paste(colnames(TR)[i],levels(TR[,i]),sep="")
          T.new <- cbind(T.new,dum)
        }
      }
      T.new <- data.matrix(T.new);
    }
  }
  
  if(is.null(formula)){
    n1 <- colnames(X)
    n2 <- colnames(TR)
    form1 <- paste("",n1[1],sep = "")
    if(length(n1)>1){
      for(i1 in 2:length(n1)){
        form1 <- paste(form1,n1[i1],sep = "+")
      }}
    formula <- paste("y~",form1,sep = "")
    formula <- paste(formula, form1,sep = " + (")
    
    formula <- paste(formula, ") : (", sep = "")
    formula <- paste(formula, n2[1], sep = "")
    if(length(n2) > 1){
      for(i2 in 2:length(n2)){
        formula <- paste(formula, n2[i2], sep = "+")
      }}
    formula1 <- paste(formula, ")", sep = "")
    formula <- formula(formula1)
  }
  
  # Define design matrix for covariates
  if(!is.null(X) || !is.null(TR)){
    yX <- cbind(cbind(X,id = 1:nrow(y))[rep(1:nrow(X), times=ncol(y)),],  species = rep(1:ncol(y), each= nrow(y)), y = c(as.matrix(y))) #reshape(data.frame(cbind(y, X)), direction = "long", varying = colnames(y), v.names = "y")
    TR2 <- data.frame(species = 1:p, TR)
    if(is.null(yXT)){
      yXT <- merge(yX, TR2, by = "species")
    }
    data <- yXT
    
    m1 <- model.frame(formula, data = data)
    term <- terms(m1)
    
    Xd <- as.matrix(model.matrix(formula, data = data))
    nXd <- colnames(Xd)
    Xd <- as.matrix(Xd[, !(nXd %in% c("(Intercept)"))])
    colnames(Xd) <- nXd[!(nXd %in% c("(Intercept)"))]
    if(!is.null(X.new)) fx <- apply(matrix(sapply(colnames(X.new), function(x){grepl(x, colnames(Xd))}), ncol(Xd), ncol(X.new)), 2, any)
    ft <- NULL;
    if(NCOL(T.new) > 0) {
      ft <- apply(matrix(sapply(colnames(T.new), function(x){ grepl(x, colnames(Xd)) }), ncol(Xd), ncol(T.new)), 2, any)
    }
    X1 <- as.matrix(X.new[,fx]);
    TR1 <- as.matrix(T.new[,ft]);
    colnames(X1) <- colnames(X.new)[fx]; colnames(TR1)<-colnames(T.new)[ft];
    nxd <- colnames(Xd)
    formulab <- paste("~",nxd[1],sep = "");
    if(length(nxd)>1) for(i in 2:length(nxd)) formulab <- paste(formulab,nxd[i],sep = "+")
    formula1 <- formulab
  }

  if(num.lv == 1) Lambda.struc <- "diagonal" ## Prevents it going to "unstructured" loops and causing chaos
  trial.size <- 1
  
  y <- as.matrix(y)
  if(any(family == "ordinal")) {
    y00 <- y[,family == "ordinal", drop=FALSE]
    if(min(y[,family == "ordinal"],na.rm=TRUE) == 0){ y[,family == "ordinal"] = y[,family == "ordinal"]+1}
  }
  if(!is.null(X)) { if(is.null(colnames(X))) colnames(X) <- paste("x",1:ncol(X),sep="") }
  
  out <-  list(y = y, X = X1, TR = TR1, num.lv = num.lv, logL = Inf, family = family, offset=offset,randomX=randomX, X.design=Xd,terms=term, method = method, Ntrials = Ntrials)
  sigmaij <- 0
  if(is.null(formula) && is.null(X) && is.null(TR)){formula ="~ 1"}
  
    randomXb <- NULL
    colMat.old <- NULL
    # Design for random slopes
    if(!is.null(randomX)||ncol(RElist$Zt)==n){
    if(!is.null(randomX)){
      #
      if(num.lv>0 && randomX.start == "res" && starting.val == "res") {randomXb <- randomX}
      #
      xb <- as.matrix(model.matrix(randomX, data = data[data$species==1, ,drop=FALSE]))
      rnam <- colnames(xb)[!(colnames(xb) %in% c("(Intercept)"))]
      xb <- as.matrix(xb[, rnam]); #as.matrix(X.new[, rnam])
      if(NCOL(xb) == 1) colnames(xb) <- rnam
      bstart <- start_values_randomX(y, X, family, formula=randomX, starting.val = randomX.start, Power = Power, link = link, Ntrials = Ntrials, start.optimizer = start.optimizer, start.optim.method = start.optim.method)
      Br <- bstart$Br
      if(jitter.var.br>0)Br <- Br + matrix(rnorm(prod(dim(B)), sd=sqrt(jitter.var.br)), nrow(Br), ncol(Br))
      sigmaB <- log(sqrt(diag(bstart$sigmaB)))
      # colMat signal strength
      if(!is.null(colMat))sigmaB <- c(sigmaB, rep(log(rho.sp.start),ifelse(colMat.rho.struct == "single", 1, ncol(xb))))
      if(ncol(xb)>1){
        sigmaij <- rep(1e-3,(ncol(xb)-1)*ncol(xb)/2)
        # artifical "cs" to uninfy code with other "path" that does not go via the randomX argument in gllvm.R
        # a bit hacky, but it works..
        sigmaijL = constructL(sigmaij)!=0
        diag(sigmaijL) = 0
        cs <- which(sigmaijL!=0, arr.ind=TRUE)
      } else {
        sigmaij <- 0
        cs <- matrix(0)
      }
    } else if(ncol(RElist$Zt)==n){
      # using lme4 formula
      xb <- as.matrix(Matrix::t(RElist$Zt))
      if(scale.X){
        for(i in 1:ncol(xb))
          if(any(!xb[,i]%in%c(0,1)))xb[,i] <- scale(xb[,i], scale = scale.X, center = scale.X)
      }
      # Throw this into randomX/xb to mimic what TMBtrait.R already does
      # Least amount of work to make this function, but not the cleanest
      out$randomX <- randomX <- formula(paste0("~", paste(colnames(xb), collapse="+")))
      if(num.lv>0 && randomX.start == "res" && starting.val == "res") {randomXb <- randomX}
      
      bstart <- start_values_randomX(y, xb, family, formula=randomX, starting.val = randomX.start, Power = Power, link = link, Ntrials = Ntrials, start.optimizer = start.optimizer, start.optim.method = start.optim.method)
      Br <- bstart$Br
      if(jitter.var.br>0)Br <- Br + matrix(rnorm(prod(dim(B)), sd=sqrt(jitter.var.br)), nrow(Br), ncol(Br))
      sigmaB <- log(sqrt(diag(bstart$sigmaB)))
      # colMat signal strength
      if(!is.null(colMat))sigmaB <- c(sigmaB, rep(log(0.5),ifelse(colMat.rho.struct == "single", 1, ncol(xb))))
      cs <- matrix(0)
      if(!is.null(RElist$cs))cs = RElist$cs
      if(ncol(cs)==2){
        sigmaij <- bstart$sigmaB[cs]
      }
    }
      colMat.old <- colMat
      if(!is.null(colMat) && is.list(colMat)){
        if(colMat.approx == "NNGP" && (length(colMat)!=2 && !is.null(nn.colMat) || !"dist"%in%names(colMat))){
          stop("if nn.colMat<p 'colMat' must be a list of length 2: one Phylogenetic covariance matrix, and one (named) distance matrix.")
        }else if(length(colMat)==1 && is.null(nn.colMat)){
          colMat <- colMat[[1]]
        }else{
          colMat.dist <- colMat$dist  
          colMat <- colMat[[which(names(colMat)!="dist")]]
          if(is.null(nn.colMat)){
            nn.colMat <- round(.3*p)
          }
        }
      }else if(is.matrix(colMat) && colMat.approx != "band"){
        nn.colMat <- p
      }else{
        nncolMat <- matrix(0)
      }
      
      if(!is.null(colMat) && all(dim(colMat)!=1)){
        if(!all(colnames(colMat) == colnames(y)))stop("Please make sure that the column names for 'y' and 'colMat' are the same.")
        colMat <- colMat[colnames(y), colnames(y)]
        if(exists("colMat.dist"))colMat.dist <- colMat.dist[colnames(y), colnames(y)]
        out$colMat <- colMat
        #is left empty, set to maximum number of columns
        if(Ab.struct%in%c("diagonal","blockdiagonal")){
          Ab.struct.rank = 0
        }else if(is.null(Ab.struct.rank) && Ab.struct != "unstructured"){
          Ab.struct.rank <- p
        }else if(is.null(Ab.struct.rank) && Ab.struct == "unstructured"){
          Ab.struct.rank <- ncol(xb)*p
        }
        
        if(ncol(colMat)!=nrow(colMat)){
          stop("Matrix for column effects must be square.")
        }
        if(ncol(colMat)!=p){
          stop("Matrix for column effects is of incorrect size.")
        }
        if(!isSymmetric(colMat, tol = 1e-12)){
          stop("Matrix for column effects is not symmetric.")
        }
        colMat <- try(cov2cor(colMat),silent = TRUE)
        # find blockstructure in colMat
        blocks = list()
        B = 1
        E = B
        if(nn.colMat == p)nncolMat <- matrix(0)
        if(nn.colMat < p)nncolMat <- NULL
        if(colMat.approx == "NNGP"){
          while(B<=p){
            while(E<p && (any(colMat[(E+1):p,B:E]!=0)|any(colMat[B:E,(E+1):p]!=0))){
              # expand block
              E = E+1;
            }
            # save block
            # here we work with blocks of the inverse of the correlation matrix
            if(nn.colMat==p)blocks[[length(blocks)+1]] = solve(colMat[B:E,B:E,drop=FALSE])
            if(nn.colMat<p){
              # here we work with blocks of the correlation matrix
              blocks[[length(blocks)+1]] = colMat[B:E,B:E,drop=FALSE]
              nncolMat <- cbind(nncolMat, sapply(1:ncol(colMat.dist[B:E,B:E,drop=FALSE]),function(i)head(order(colMat.dist[B:E,B:E,drop=FALSE][i,])[order(colMat.dist[B:E,B:E,drop=FALSE][i,])<i],min(i, nn.colMat))[1:p]))
            }
            E = E+1;
            B = E;
          }
        }else{
          while(B<=p){
            while(E<p && (any(colMat[(E+1):p,B:E]!=0)|any(colMat[B:E,(E+1):p]!=0))){
              # expand block
              E = E+1;
            }
            # save block
            if(nn.colMat<p && colMat.approx == "band"){
              blocks[[length(blocks)+1]] = colMat[B:E,B:E,drop=FALSE]
              nncolMat <- cbind(nncolMat, sapply(1:ncol(colMat[B:E,B:E,drop=FALSE]),function(i)(((i-1):(i-nn.colMat))[(i-1):(i-nn.colMat)>0])[1:p]))
            }
            E = E+1;
            B = E;
          }
        }
        nncolMat[is.na(nncolMat)] <- 0 ## using zeros to represent an empty cell
        blocksp <- unlist(lapply(blocks, ncol))
        # store total species and nr of species per block in first column, 0 and log determinants of each block in second column
        blocks = append(list(cbind(c(p,blocksp),c(0,unlist(lapply(blocks,function(x)-determinant(x)$modulus))))), blocks)
        # check that rank is not over blocksize
        if(Ab.struct!="unstructured"){
          Abranks <- ifelse(Ab.struct.rank>blocksp,blocksp,Ab.struct.rank)
        }else{
          Abranks <- ifelse(Ab.struct.rank>(ncol(xb)*blocksp),ncol(xb)*blocksp,Ab.struct.rank)
        }        
        rhoSP <- TRUE
      }else{
        colMat <- matrix(0)
        blocks <- list(matrix(0))
        Abstruc <- Abranks <- 0
        rhoSP <- FALSE
      }
    }else if(is.null(randomX) && ncol(RElist$Zt)!=n){
      nncolMat <- matrix(0)
      xb <- Br <- matrix(0); sigmaB <- 1; sigmaij <- 0; Abb <- 0 
      colMat <- cs <- matrix(0)
      Abstruc <- Abranks <- 0
      blocks <- list(matrix(0))
      rhoSP <- FALSE
    }
    if(xbSparse){
      xbD <- matrix(nrow = 0, ncol = 0)
      xbSp <- as(xb, "TsparseMatrix")
    }else{
      xbD <- xb
      xbSp <- as(matrix(0), "TsparseMatrix")
    }
    if(is.null(randomX) || Ab.struct%in%c("diagonal","MNdiagonal","diagonalCL1")) Ab.diag.iter <- 0
    
    num.X <- dim(X)[2]
    num.T <- dim(TR)[2]
    phi <-phis <- NULL
    ZINBphi <- ZINBphis <- NULL
    sigma <- 1
    
    #### Calculate starting values
    if(ncol(RElist$Zt)==n) {
      yXT <- cbind(yXT, xb, row.names = NULL)
      data <- cbind(data,xb, row.names = NULL)
    }

    res <- start_values_gllvm_TMB(y = y, X = data[data$species==1,, drop=FALSE], TR = TR1, xr = xr, dr = dr, csR = csR, proptoMats = proptoMats, trmsize = trmsize, cstruc = cstruc, family = family, offset=offset, trial.size = trial.size, num.lv = num.lv, start.lvs = start.lvs, starting.val=starting.val,Power=Power,formula = formula, jitter.var=jitter.var, #!!!
                                  yXT = yXT, TMB = TRUE, link=link, randomX = randomXb, beta0com = beta0com, zeta.struc = zeta.struc, disp.group = disp.group, method=method, Ntrials = Ntrials, Ab.struct = Ab.struct, Ab.struct.rank = Ab.struct.rank, colMat = colMat.old, nn.colMat = nn.colMat, start.optimizer = start.optimizer, start.optim.method = start.optim.method)
    
    if(is.null(res$Power) && any(family == "tweedie"))res$Power=1.1
    if(any(family=="tweedie")){
      Power = res$Power
      ePower = log((Power-1)/(1-(Power-1)))
      if(ePower==0)ePower=ePower-0.01
    }else{
      ePower = 0
    }
    ## Set initial values
    
    if(!is.null(start.params)){
      if(all(dim(start.params$y)==dim(y))){
        res$params[,1] <- start.params$params$beta0
        # common env params or different env response for each spp
        B <- NULL
        if(!is.null(TR) && !is.null(X) && !is.null(start.params$TR) && !is.null(start.params$X) && all(colnames(TR) %in% colnames(start.params$TR)) && all(colnames(X) %in% colnames(start.params$X))) {
          res$B <- start.params$params$B[colnames(xb)];
        }
        
        # fourth <- inter <- NULL; if(!is.null(TR) ) inter <- start.params$params$fourth   # let's treat this as a vector (vec(B'))'
        # vameans <- theta <- lambda <- NULL
        
        row.params.random <- row.params.fixed <- NULL
        if(!isFALSE(row.eff) && (nrow(dr)==n) || (nrow(xr)==n)) {
          if (!isFALSE(start.params$row.eff)) {
            if(all.equal(allbars(start.params$row.eff), allbars(row.eff)))res$row.params.random <- row.params.random <- start.params$params$row.params.random
            if(all.equal(nobars1_(start.params$row.eff), nobars1_(row.eff)))res$row.params.fixed <- row.params.fixed <- start.params$params$row.params.fixed
            if(nrow(dr)==n) {
              res$sigma <- sigma <- start.params$params$sigma
              res$sigmaijr <- start.params$sigmaijr
            }
          } 
        } 
        
        if((start.params$num.lv > 0) && num.lv>0) {
          res$sigma.lv <- start.params$params$sigma.lv[1:num.lv]
          res$params <- cbind(res$params[,1, drop=FALSE], start.params$params$theta) ## LV coefficients
          res$index<- start.params$lvs
          # lambda <- start.params$A
          if(class(start.params)[2]=="gllvm.quadratic" && quadratic != FALSE){
            res$params <- cbind(res$params[,c(1:(num.lv+1)), drop=FALSE], start.params$params$theta[,-c(1:start.params$num.lv),drop=F])
          }else if(class(start.params)[1]=="gllvm" && quadratic != FALSE){
            if(start.struc=="LV"|quadratic=="LV"){
              res$params <- cbind(res$params[,c(1:(num.lv+1)), drop=FALSE], matrix(quad.start, ncol = num.lv, nrow = 1))
            }else if(start.struc=="all"&quadratic=="all"){
              res$params <- cbind(res$params[,c(1:(num.lv+1)), drop=FALSE], matrix(quad.start, ncol = num.lv, nrow = p))
            }
          }
        }
        if(num.lv.cor>0){ # sigmas are scale parameters # just diagonal values, not
          if(is.numeric(start.params$params$rho.lv) & ((cstruclvn == 2) | (cstruclvn == 4))) {
            # if(cstruclvn == 4) start.params$params$rho.lv <- start.params$params$rho.lv[,-ncol(start.params$params$rho.lv), drop=FALSE]
            scaledc = colMeans(as.matrix(start.params$params$rho.lv)); 
            if(length(scaledc) < ncol(distLV) ) scaledc <- rep(scaledc, ncol(distLV))[1:ncol(distLV)]
          }
        }
        if(any(family %in% c("negative.binomial","negative.binomial1")) && any(start.params$family %in% c("negative.binomial","negative.binomial1")) && !is.null(start.params$params$phi)) {res$phi<-start.params$params$phi}
        # 
        #   if(!is.null(randomX)){
        #   Br <- start.params$params$Br
        #   sigmaB <- sqrt(diag(start.params$params$sigmaB))
        #   sigmaij <- diag(1/sigmaB)%*%start.params$params$sigmaB%*%diag(1/sigmaB)
        #   sigmaB <- log(sigmaB)
        #   sigmaij <- t(chol(sigmaij))
        #   sigmaij <- sigmaij[lower.tri(sigmaij)]
        #   if(!is.null(start.params$params$rho.sp))sigmaB <- c(sigmaB, log(-log(start.params$params$rho.sp)))
        # }
        if(!is.null(start.params$params$rho.sp))rho.sp.start <- start.params$params$rho.sp
      } else { 
        stop("Starting model needs to be fitted to the same data.")
        # findproblem = c("y","X","TR", "row.eff")[!c(all(dim(start.params$y)==dim(y)), is.null(X)==is.null(start.params$X), is.null(TR)==is.null(start.params$TR), isTRUE(all.equal(row.eff, start.params$row.eff)))]
        # stop("Model which is set as starting parameters isn't the suitable you are trying to fit. Check that attributes y, X, TR and row.eff match to each other. Problem in: ", findproblem);
      }
    }
    
    
    
      beta0 <- res$params[,1]
      # common env params or different env response for each spp
      B <- NULL
      if(!is.null(TR) && !is.null(X)) {
        B <- c(res$B)[1:ncol(Xd)]
        if(any(is.na(B))) B[is.na(B)] <- 0
      }
      row.params <- row.params.random <- row.params.fixed <- NULL
      
      if ((nrow(xr)==n) || (nrow(dr)==n)) {
        row.params.random <- res$row.params.random
        row.params.fixed <- res$row.params.fixed
        sigma <- res$sigma
        sigmaijr <- res$sigmaijr
      }
      
      vameans <- theta <- lambda <- NULL
      
      if(num.lv > 0) {
        sigma.lv <- res$sigma.lv
        if(!is.null(randomXb) && all(family != "ordinal")){
          Br <- res$Br
          sigmaB <- (res$sigmaB)
          if(length(sigmaB)>1 && ncol(RElist$Zt)!=n) sigmaij <- rep(1e-3,length(res$sigmaij))
          if(length(sigmaB)>1 && ncol(RElist$Zt)==n && ncol(cs)>1) sigmaij <- rep(1e-3,nrow(cs))
          sigmaB <- log(sqrt(diag(sigmaB)))
          if(rhoSP){sigmaB <- c(sigmaB, rep(log(-log(0.5)),ifelse(colMat.rho.struct == "single", 1, ncol(xb))))}
          if(randomX.start == "res" && !is.null(res$fitstart)){
            if(sum(names(res$fitstart$TMBfnpar) == "sigmaij")){
              res$sigmaij <- sigmaij <- res$fitstart$TMBfnpar[names(res$fitstart$TMBfnpar) == "sigmaij"] 
              sigmaij <- constructL(sigmaij)
            }
            if(ncol(cs)>1){
              sigmaij <- sigmaij[cs]
            }else{
              sigmaij <- 0
            }
          }
        }
        if(start.struc=="LV"&quadratic!=FALSE){
          lambda2 <- matrix(sqrt(quad.start), ncol = num.lv, nrow = 1)  
        }else if(start.struc=="all"&quadratic!=FALSE){
          lambda2 <- matrix(sqrt(quad.start), ncol = num.lv, nrow = p)
        }else if(quadratic==FALSE){
          lambda2 <- 0
        }
        if(quadratic != FALSE){
          res$params <- cbind(res$params, matrix(lambda2,nrow=p,ncol=num.lv))  
        }else{
          res$params <- res$params
        }
        
        vameans <- res$index
        theta <- as.matrix(res$params[,(ncol(res$params) - num.lv + 1):ncol(res$params)])#fts$coef$theta#
        theta[upper.tri(theta)] <- 0
        if(Lambda.struc == "unstructured") {
          lambda <- array(NA,dim=c(n,num.lv,num.lv))
          for(i in 1:n) { lambda[i,,] <- diag(rep(1,num.lv),num.lv) }
        }
        if(Lambda.struc == "diagonal") {
          lambda <- matrix(1,n,num.lv)
        }
        zero.cons <- which(theta == 0)
        if(num.lv.cor>0){ # In correlation model, 
          rho_lvc<- rep(0, num.lv.cor);
          if((cstruclvn == 2) | (cstruclvn == 4)) {
            if(is.null(rangeP)) {
              rangeP = AD1 = (apply(as.matrix(distLV),2,max)-apply(as.matrix(distLV),2,min))/scalmax
            } else {
              AD1 = rep(rangeP, ncol(distLV))[1:ncol(distLV)]
            }
            scaledc<-log(AD1)
          }
        }
        # if(family == "betaH"){ # Own loadings for beta distr in hurdle model
        #   thetaH <- t(theta%*%diag(sigma.lv, nrow = length(sigma.lv), ncol = length(sigma.lv)))
        # }
        
        if(n.init > 1 && !is.null(res$mu) && starting.val == "res" && all(family != "tweedie")) {
          if(any(family %in% c("ZIP","ZINB","ZIB", "ZNIB", "beta.binomial"))) {
            famstart =family
            famstart[family %in% c("ZIP","ZINB")] <- "poisson"
            famstart[family %in% c("ZIB", "ZNIB", "beta.binomial")] <- "binomial"
            lastart <- FAstart(res$mu, family=famstart, y=y, num.lv = num.lv, phis = res$phi, jitter.var = jitter.var[1],  zeta.struc=zeta.struc, zeta = res$zeta, disp.group=disp.group, link = link)
          } else {
            lastart <- FAstart(res$mu, family=family, y=y, num.lv = num.lv, phis = res$phi, jitter.var = jitter.var[1], zeta.struc=zeta.struc, zeta = res$zeta, disp.group=disp.group, link = link)
          }
          # lastart$gamma = lastart$gamma*0.5
          # lastart$index = lastart$index*0.5
          sigma.lv <- diag(lastart$gamma)
          sigma.lv <- pmax(pmin(sigma.lv,1.5), 0.5)
          res$sigma.lv <- sigma.lv
          res$params[,(ncol(res$params)-num.lv+1):ncol(res$params)] <- theta <- t(t(lastart$gamma)/(sigma.lv)) #lastart$gamma #
          res$index <- vameans<-lastart$index #t(t(*siggamma)) #/max(lastart$index)
          
        }
      }else{
        sigma.lv <- matrix(0)
      }
      
    if (is.null(offset))  offset <- matrix(0)
    
### Starting values for dispersion/shape parameters
      phis <- NULL
      ZINBphis <- NULL
      phi_family = c("negative.binomial","negative.binomial1", "tweedie",
                     "ZIP", "ZIB", "ZINB", "ZNIB",
                     "gaussian", "gamma", "beta", "betaH", "orderedBeta", "beta.binomial")
      shape_family = c("gaussian", "gamma", "beta", "betaH", "orderedBeta")
      ZI_family = c("ZIP","ZIB", "ZINB", "ZNIB")
      
      if (any(family %in% phi_family) && !is.null(res$phi)) {
        phis <- res$phi

        # Dispersion parameters:
        if (any(family %in% c("negative.binomial","negative.binomial1", "tweedie"))) {
          if (any(na.omit(phis > 10)))
            phis[phis > 10] <- 10
          if (any(na.omit(phis < 0.1)))
            phis[phis < 0.1] <- 0.1
          res$phi <- phis
        }
        
        # Shape/variance parameters
        if (any(family %in% c("betaH", "orderedBeta"))) {
          phis[family %in% c("betaH", "orderedBeta")] <- rep(5,p)[family %in% c("betaH", "orderedBeta")]
        }
        
        # Zero inflation parameters:
        if(any(family %in% c("ZIP", "ZIB", "ZINB"))) {
          phis[family %in% c("ZIP", "ZIB", "ZINB")] <- (phis / (1 - phis))[family %in% c("ZIP", "ZIB", "ZINB")]
        }
        # Inverse of phi implementation:
        if (any(family %in% c("negative.binomial","negative.binomial1") )) {
          phis[family %in% c("negative.binomial","negative.binomial1")] <- 1/phis[family %in% c("negative.binomial","negative.binomial1")]
        }
      }
      
      if (any(family %in% c("ZINB", "ZNIB")) && !is.null(res$ZINB.phi)) {
        ZINBphis <- res$ZINB.phi

        if (any(na.omit(ZINBphis > 100)))
          ZINBphis[ZINBphis > 100] <- 100
        if (any(na.omit(ZINBphis < 0.01)))
          ZINBphis[ZINBphis < 0.01] <- 0.01
        res$ZINB.phi <- ZINBphis
        if(any(family %in% "ZINB"))ZINBphis[family %in% "ZINB"] <- 1/ZINBphis[family %in% "ZINB"]
      }
      
      # ZIP probability if not initialized
      if (any(family %in%ZI_family) && (starting.val != "res")) {
        if(length(unique(disp.group))!=p){
          phis1 <- sapply(sort(na.omit(unique(disp.group))),function(x)mean(y[,which(disp.group==x)]==0, na.rm=TRUE))*0.98 + 0.01
          phis[family %in%ZI_family] <- (phis1[match(disp.group, sort(na.omit(unique(disp.group))))])[family %in%ZI_family]
        }else{
          phis[family %in%ZI_family] <- (colMeans(y[,family %in%ZI_family, drop=FALSE] == 0, na.rm=TRUE) * 0.98) + 0.01
        }
      }
    
### Starting values for cut-off parameters
      zeta <- NULL
      zetaO = NULL
      if(any(family%in%c("ordinal", "orderedBeta"))){
        if(any(family%in%c("ordinal"))){
          K = max(y00,na.rm=TRUE)-min(y00,na.rm=TRUE)
        } else {K=2}
        
        if(zeta.struc =="common") {
          if(any(family%in%c("orderedBeta"))){
            zeta <- c(zeta, res$zeta[1], log(res$zeta[2]-res$zeta[1]))
            zetaO <- c(zetaO, rep(TRUE,2))

            if(!is.null(zetacutoff)){
              zeta<- c(zetacutoff[1], log(zetacutoff[2]-zetacutoff[1]))
            }
          }
          if(any(family%in%c("ordinal"))){
            zeta <- c(zeta, res$zeta[(length(res$zeta)-(K-1)+1):length(res$zeta)])
            zetaO <- c(zetaO, rep(FALSE,(K-1)))
          }
        } else if(zeta.struc =="species") {
          o_ind <- c(1:p)[family%in%c("ordinal", "orderedBeta")]
          for (j in o_ind) {
            if(family[j]=="ordinal"){
              zeta <- c(zeta, na.omit(res$zeta[j,-1]))
              zetaO <- c(zetaO, rep(FALSE,length(na.omit(res$zeta[j,-1]))))
            } else {
              if(!is.null(zetacutoff)){
                zeta<- c(zeta, zetacutoff[1], log(zetacutoff[2]-zetacutoff[1]))
              } else {
                zeta <- c(zeta, res$zeta[j,1], log(res$zeta[j,2]-res$zeta[j,1]))
              }
              zetaO <- c(zetaO, rep(TRUE,2))
            }
          }
        }
        # K = max(y00)-min(y00)
        # if(zeta.struc=="species"){
        #   zeta <- c(zeta, t(fit$zeta[,-1]))
        #   zeta <- zeta[!is.na(zeta)]
        # }else{
        #   zeta <- c(zeta, fit$zeta[-1])
        # }
      } else {
        zeta = 0
      }
    
### Jittering for row effs/random coefs
    if(jitter.var.r>0){ 
      if(nrow(dr)==n) row.params.random <- row.params.random + rnorm(length(row.params.random), 0, sd = sqrt(jitter.var.r));
      if(!is.null(randomX)) Br <- Br + t(MASS::mvrnorm(p, rep(0, nrow(Br)),diag(nrow(Br))*jitter.var.br));
    }
    
    q <- num.lv
    
    a <- c(beta0)
    if(num.lv > 0) {
      # diag(theta) <- log(diag(theta)) # !!!
      theta <- theta[lower.tri(theta, diag = F)]
      u <- vameans
    }

    if(!is.null(phis)) {
      phi=(phis)
    } else { 
      phi <- rep(1, p)+runif(p,0,0.001); 
      if (any(family %in% c("betaH", "orderedBeta"))) {
        phi[family %in% c("betaH", "orderedBeta")] <- rep(5,p)[family %in% c("betaH", "orderedBeta")]
      }
      res$phi <- phi
    }
    
    if(!is.null(ZINBphis)) {
      ZINBphi <- ZINBphis 
    } else { 
      ZINBphi <- rep(1, p)+runif(p,0,0.001)  
      if(any(family %in% c("ZINB", "ZNIB"))) res$ZINBphi <- ZINBphi
    }
    
    nlvr=num.lv
    if(!is.null(row.params.fixed)){ r0f <- row.params.fixed} else {r0f <- rep(0,ncol(xr))}
    if(nrow(dr)!=n){r0r <- 0;sigmaijr <- 0}
    if(ncol(csR)<2)sigmaijr <- 0
    if(nrow(xr)!=n)r0f <- 0
    if(!is.null(row.params.random)){
      r0r <- row.params.random
    }
    
    optr <- timeo <- NULL
    
## map.list defines parameters which are not estimated in this model
    
    map.list <- list()    
    if(is.list(setMap)) map.list <- setMap
    # thetaH = matrix(0)
    # map.list$thetaH = factor(NA)
    # map.list$bH <- factor(NA) # not used
    map.list$b_lv <- factor(NA) # not used
    if(ncol(cs)<2)map.list$sigmaij <- factor(NA)
    map.list$sigmab_lv = factor(NA)
    map.list$Ab_lv = factor(NA)
    if(all(!(family %in% phi_family))) { # If non of the families among "phi"-families
      map.list$lg_phi <- factor(rep(NA,p))
    } else if(any(family %in% phi_family)){
      disp.group[!(family %in% phi_family)] = NA
      map.list$lg_phi <- factor(disp.group)
      if(any(family=="tweedie") && !is.null(Power))map.list$ePower = factor(NA)
      if(any(family %in% c("ZINB", "ZNIB"))& is.null(map.list$lg_phiZINB))map.list$lg_phiZINB <- factor(disp.group)
    }
    
    if(all(!(family %in% c("ordinal","orderedBeta")))) map.list$zeta <- factor(NA)
    if(any(family %in% c("orderedBeta"))){
      if(zeta.struc=="species"){
        zetamap = c(1:length(zeta))
        zetaindex = zetaO*1
        zetaindex[zetaO] <- 1:2
        if(!all(colSums(y==0, na.rm = TRUE)>0))
          zetamap[zetaindex ==1] <- zetamap[zetaindex==1][1]
        if(!all(colSums(y==1, na.rm = TRUE)>0))
          zetamap[zetaindex ==2] <- zetamap[zetaindex==2][1]
        map.list$zeta = factor( zetamap)
      }
      if(("zeta" %in% names(setMap)) | ("zetacutoff" %in% names(setMap))){ 
        if(any(names(setMap) == "zetacutoff")) {
          map.list$zetacutoff = NULL
          names(setMap)[names(setMap) == "zetacutoff"] = "zeta"
        }
        map.list$zeta= factor(setMap$zeta)
        if(all(family %in% c("orderedBeta")) & zeta.struc=="species"){
          if((all(is.na(setMap$zeta[(length(setMap$zeta)/2 +1):(length(setMap$zeta))])) & !all(is.na(setMap$zeta)) ) | 
             (any(na.omit(setMap$zeta[(1:(length(setMap$zeta)/2))*2-1] == setMap$zeta[(1:(length(setMap$zeta)/2))*2]))) ){
            message0<- "The ordering of zeta cutoff parameters has been changed from 2.0.7 onwards, 
            such that cut off parameters for ordered Beta model 
            are ordered according to response variables. 
            Looks like order in your mapping is different, as: \n"
            message1 <- message2 <- NULL
            if((any(na.omit(setMap$zeta[(1:(length(setMap$zeta)/2))*2-1] == setMap$zeta[(1:(length(setMap$zeta)/2))*2])))) {
              message1<-  
                "- Lower cutoff (for zeros) and upper cutoff (for ones) parameters can't be mapped to be same value. 
              So looks like the order in your mapping follows the old version. \n"
            }
            if((all(is.na(setMap$zeta[(length(setMap$zeta)/2 +1):(length(setMap$zeta))])) & !all(is.na(setMap$zeta)) )){
              message2<-
                "- The last half of the mapping vector is set to NA, 
              so looks like you are trying to fix the upper cutoff parameters (for ones) in your mapping \n"
            }
            message(paste(message0, message1, message2, "Thus mapping vector is reordered."))
            
            # Reorder zeta mapping
            map.list$zeta<- setMap$zeta <- factor(c(matrix(as.numeric(setMap$zeta), 2, byrow = TRUE)))
            
          }
        }
      }
    }
    if(all(family != "tweedie")){map.list$ePower = factor(NA)}
    if(any(!family %in% c("ZINB", "ZNIB"))){
      mapZINB <- 1:p; if(!is.null(disp.group)) mapZINB <- disp.group
      mapZINB[!(family %in% c("ZINB", "ZNIB"))] <- NA
      map.list$lg_phiZINB <- factor(mapZINB)
    }
    if(nrow(xr)!=n){
      map.list$r0f <- factor(NA)
    }
    if(nrow(dr)!=n){
      map.list$r0r <- factor(NA)
    }
    if(ncol(csR)<2)map.list$sigmaijr <- factor(NA)
    
    extra <- c(rep(0,p),1,0)
    
    # Common intercept
    if(beta0com){
      # extra[2] <- 0
      # Xd<-cbind(1,Xd)
      # print(a)
      # a <- a*0
      # B<-c(mean(a),B)
      # map.list$b<-factor(rep(NA,length(a)))
      map.list$b <- factor(rep(1, p))
      a <- rep(mean(a), p)
    }
    
    
    ## Set up starting values for scale (and shape) parameters for correlated LVs
    if(num.lv.cor>0 & cstruclvn>0){
      rho_lvc<- matrix(rep(0, num.lv.cor*length(times)), num.lv.cor, length(times))
      if(cstruclvn==2){ #"corExp"
        if(is.null(rho.lv)) {
          rho.lv=rep(0, num.lv.cor) 
        } else if(length(rho.lv)==num.lv.cor) {
          rho.lv=c(log(rho.lv))
        }
        rho_lvc<- matrix(c(rep(mean(scaledc), each=num.lv.cor*length(times))), num.lv.cor, length(times))
      } else if(cstruclvn==4){#"corMatern"
        if(is.null(rho.lv)) {
          rho.lv=rep(log(MaternKappa), each=num.lv.cor)
        } else if(length(rho.lv)==num.lv.cor) {
          rho.lv=c(log(rho.lv))
        }
        rho_lvc<- matrix(c(rep(mean(scaledc), each=num.lv.cor*length(times)), rho.lv), num.lv.cor, length(times)+1)
        # rho_lvc<- matrix(rho.lv,nrow = num.lv.cor)
      }
      # else {
      #   map.list$scaledc = factor(rep(NA, length(scaledc)))
      # }
      
      if(cstruclvn %in% c(1,3,2,4)){
        iv<-rep(1:nrow(rho_lvc), ncol(rho_lvc)); 
        if(!is.null(setMap$rho_lvc)){
          if((length(setMap$rho_lvc)==length(rho_lvc))) 
            iv = (setMap$rho_lvc)
          map.list$rho_lvc = factor(iv)
        } else if(cstruclvn==2){ #cstruc=="corExp"
          maprho = matrix(iv, nrow(rho_lvc), ncol(rho_lvc))
          map.list$rho_lvc = factor(c(maprho))
        } else if(cstruclvn==4){ #cstruc=="corMatern"
          # Fix matern smoothness by default
          maprho = matrix(iv, nrow(rho_lvc), ncol(rho_lvc))
          maprho[, ncol(maprho)] = NA
          map.list$rho_lvc = factor(c(maprho))
        } else {
          map.list$rho_lvc = factor(iv)
        }
      }
      res$rho.lv = rho_lvc
    } else {
      rho_lvc <- matrix(0)
      map.list$rho_lvc = factor(NA) 
    }
    
    
### set starting values for variational distribution covariances
    # Variational covariances for latent variables
    if(num.lv > 0){
      if(is.null(start.params) || start.params$method=="LA" || num.lv.cor>0){
        if(Lambda.struc=="diagonal" || (Lambda.struc=="bdNN") || (Lambda.struc=="LR") || diag.iter>0){
          Au <- log(rep(Lambda.start[1],num.lv*n))
        } else{
          Au <- c(log(rep(Lambda.start[1],num.lv*n)),rep(0,num.lv*(num.lv-1)/2*n)) #1/2, 1
        }
      } else{
        Au <- NULL
        for(d in 1:num.lv) {
          if(start.params$Lambda.struc=="unstructured" || length(dim(start.params$A))==3){
            Au <- c(Au,log(start.params$A[,d,d]))
          } else {
            Au <- c(Au,log(start.params$A[,d]))
          }
        }
        if(Lambda.struc!="diagonal" && diag.iter==0){
          Au <- c(Au,rep(0,num.lv*(num.lv-1)/2*n))
        }
      }
    } else { Au <- 0}
    
    # Variational covariances for structured/correlated LVs
    if((num.lv.cor>0) & (method %in% c("VA", "EVA"))){
      if(corWithinLV) {
        if(diag.iter>0){
          if(Astruc>=3){
            Au <- c(Au[1:(sum(times))])
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          }
        } else {
          if(Lambda.struc == "unstructured" && Astruc==1) {
            Au <- c(Au[1:(sum(times)*num.lv.cor)], rep(0,sum(times*(times-1)/2)*num.lv.cor) )
          } else if(Lambda.struc == "bdNN" && Astruc==2){
            Au <- c(Au[1:(sum(times)*num.lv.cor)], rep(0,nrow(NN)*num.lv.cor) )
          } else if(Astruc==3) {
            Au <- c(Au[1:(sum(times))], rep(0,sum(times*(times-1)/2)) )
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          } else if(Astruc==4) {
            Au <- c(Au[1:(sum(times))], rep(0,nrow(NN)) )
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          } else if(Astruc==5) {
            Au <- c(Au[1:(sum(times))])
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          }}
      } else {
        if(diag.iter>0){
          if(Astruc<3){
            Au <- c(Au[1:(nu*num.lv.cor)])
          } else {
            Au <- c(Au[1:(nu)])
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          }
        } else {
          if(Lambda.struc == "unstructured" && Astruc==1 & cstruclvn==0){
            Au <- c(Au[1:(nu*num.lv.cor)], rep(0, nu*num.lv.cor*(num.lv.cor-1)/2))
          } else  if(Astruc==1){
            Au <- c(Au[1:(nu*num.lv.cor)], rep(0, num.lv.cor*nu*(nu-1)/2) )
          } else  if(Astruc==2){
            Au <- c(Au[1:(nu*num.lv.cor)], rep(0,nrow(NN)*num.lv.cor) )
          } else  if(Astruc==3){
            Au <- c(Au[1:(nu)], rep(0,sum(lower.tri(matrix(0,nu,nu)))) )
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          } else  if(Astruc==4){
            Au <- c(Au[1:(nu)], rep(0,nrow(NN)) )
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          } else  if(Astruc==5){
            Au <- c(Au[1:(nu)] )
            AQ<-diag(rep(log(Lambda.start[1]),num.lv.cor),num.lv.cor)
            Au<-c(Au,AQ[lower.tri(AQ, diag = TRUE)])
          } else  if(Astruc==0){
            Au <- c(Au[1:(nu*num.lv.cor)])
          }
        }
      }
      # if(corWithinLV) {
      #   if(Lambda.struc == "unstructured" && Astruc==1) {
      #     Au <- c(Au[1:(n*num.lv.cor)], rep(0,sum(lower.tri(matrix(0,n,n))[,1:2])*num.lv.cor) )
      #   } else if(Lambda.struc == "bdNN" && Astruc==2){
      #     Au <- c(Au[1:(n*num.lv.cor)], rep(0,nrow(NN)*num.lv.cor*nu) )
      #     # Au <- c(Au[1:(n*num.lv.cor)], rep(0,length(NN)*num.lv.cor) )
      #   }
      # } else {
      #   u <- as.matrix(u[1:nu,])
      #   Au <- Au[1:(nu*num.lv.cor)]
      #   if(Lambda.struc == "unstructured" && Astruc==1 & cstruclvn==0 & diag.iter==0){
      #     Au <- c(Au[1:(nu*num.lv.cor)], rep(0, nu*num.lv.cor*(num.lv.cor-1)/2))
      #   } else {
      #     Au <- Au[1:(nu*num.lv.cor)]
      #   }
      # }
    }else{
      Abstruc <- 0
    }
      
    # Variational covariances for  random rows
    if(nrow(dr)==n){
      lg_Ar <- rep(log(Lambda.start[2]), sum(trmsize[2,!grepl("ustruc", cstruc)| cstruc == "ustruc"]*trmsize[1,!grepl("ustruc", cstruc)| cstruc == "ustruc"]))
      if(any(grepl("ustruc", cstruc) & cstruc != "ustruc")){
        lg_Ar <- c(lg_Ar, rep(log(Lambda.start[2]), sum(trmsize[2,grepl("ustruc", cstruc) & cstruc != "ustruc"]) + sum(trmsize[1,grepl("ustruc", cstruc) & cstruc != "ustruc"])-sum(grepl("ustruc", cstruc) & cstruc != "ustruc")))
      }
      
      if(Ar.struc!="diagonal" && diag.iter == 0){
        if(any(!grepl("ustruc", cstruc)& !cstruc %in% c("diag","ustruc"))){
          lg_Ar <- c(lg_Ar, rep(1e-3, sum(trmsize[2,!grepl("ustruc", cstruc)& !cstruc %in% c("diag","ustruc")]*trmsize[1,!grepl("ustruc", cstruc)& !cstruc %in% c("diag","ustruc")]*(trmsize[2,!grepl("ustruc", cstruc)& !cstruc %in% c("diag","ustruc")]*trmsize[1,!grepl("ustruc", cstruc)& !cstruc %in% c("diag","ustruc")]-1)/2)))  
        }
        # block diagonal for "unstructured" REs (kronecker)
        if(any(cstruc %in% c("ustruc"))){
          lg_Ar <- c(lg_Ar, rep(1e-3, sum(trmsize[2,cstruc %in% c("ustruc")]*trmsize[1,cstruc %in% c("ustruc")]*(trmsize[1,cstruc %in% c("ustruc")]-1)/2)))  
        }
        if(any(grepl("ustruc", cstruc)&cstruc != "ustruc")){
          lg_Ar<-c(lg_Ar, rep(1e-3, sum(trmsize[1,grepl("ustruc", cstruc)&cstruc != "ustruc"]*(trmsize[1,grepl("ustruc", cstruc)&cstruc != "ustruc"]-1)/2) + sum(trmsize[2,grepl("ustruc", cstruc)&cstruc != "ustruc"]*(trmsize[2,grepl("ustruc", cstruc)&cstruc != "ustruc"]-1)/2)))  
        }
      }
    } else {lg_Ar <- 0}
    
    
    # Variational covariances for  random slopes of envs
    if(!is.null(randomX)){
      if(length(Lambda.start)>2) { 
        a.var <- Lambda.start[3];
      } else {a.var <- 0.5;}
      
      if(randomX.start == "res" && !is.null(res$fitstart$Ab)){ # !!!! && !is.null(res$fitstart$Ab)
        if(Ab.struct == "diagonal" || Ab.struct== "blockdiagonal"){
          Abstruc <- 0
          Abb <- log(sqrt(unlist(lapply(res$fitstart$Ab,diag))))
          if(Ab.struct == "blockdiagonal" && Ab.diag.iter == 0){
            Abb<-c(Abb, rep(1e-3, p*ncol(xb)*(ncol(xb)-1)/2))
          }
        }else if(Ab.struct == "MNdiagonal" || Ab.struct == "MNunstructured" || (Ab.struct=="diagonalCL2" && Ab.diag.iter == 1) || (Ab.struct=="CL1" && Ab.diag.iter == 1) || (Ab.struct=="CL2" && Ab.diag.iter == 1)){
          Abstruc <- 1
          #matrix normal VA matrix
          Abb <- log(sqrt(unlist(lapply(res$fitstart$Ab,diag))[c(1:ncol(xb),(ncol(xb)+2):(ncol(xb+1)+p))]))
          if(Ab.struct == "MNunstructured" && Ab.diag.iter == 0){
              Abb<-c(Abb, c(rep(1e-2, ncol(xb)*(ncol(xb)-1)/2)))
          }
          Abb <- c(Abb, rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
        }else if(Ab.struct == "diagonalCL2" || (Ab.struct=="unstructured" && Ab.diag.iter==1)){
          Abstruc <- 2
          Abb <- log(sqrt(unlist(lapply(res$fitstart$Ab,diag))))
          Abb <- c(Abb,rep(1e-3, ncol(xb)*sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
          }else if(Ab.struct %in%c("CL1","diagonalCL1")){
          Abstruc <- 3
          Abb <- c(log(sqrt(unlist(lapply(res$fitstart$Ab,diag)))),rep(log(a.var), p*ncol(xb)+p-length(blocksp)))
          if(Ab.struct=="CL1" && Ab.diag.iter == 0)Abb <- c(Abb, rep(1e-2, p*ncol(xb)*(ncol(xb)-1)/2)) # rest blockdiagonal
          Abb <- c(Abb, rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks))) # rest p*p
        }else if(Ab.struct %in%c("CL2")){
          Abstruc <- 4
          Abb <- rep(log(a.var), ncol(xb)-1)
          # need to reorder these
          for(i in 1:length(blocksp)){
            Abb <- c(Abb, log(sqrt(unlist(lapply(res$fitstart$Ab,diag))))[rep(c(1,blocksp[-length(blocksp)]+1)[i]:cumsum(blocksp)[i], ncol(xb))+rep(rep(p,ncol(xb))*(0:(ncol(xb)-1)),each=blocksp[i])])
          }
          if(Ab.struct=="CL2" && Ab.diag.iter == 0)Abb <- c(Abb, rep(1e-3, ncol(xb)*(ncol(xb)-1)/2)) # rest blockdiagonal
          Abb <- c(Abb, rep(1e-3, sum(blocksp*Abranks*ncol(xb)-ncol(xb)*Abranks-ncol(xb)*Abranks*(Abranks-1)/2))) # rest p*p
        }else if(Ab.struct == "unstructured"){
          Abstruc <- 5
          Abb <- log(sqrt(unlist(lapply(res$fitstart$Ab,diag))))
          if(ncol(colMat)==p){
            Abb <- c(Abb,rep(1e-3, sum(ncol(xb)*blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
          }else{
            Abb <- c(Abb,rep(1e-3, p*ncol(xb)*(p*ncol(xb)-1)/2))
          } 
        }
        res$Br <- Br
        res$Ab <- c(sqrt(unlist(lapply(res$fitstart$Ab,diag))))
      }else{
        if(Ab.struct == "diagonal" || Ab.struct== "blockdiagonal"){
          Abstruc <- 0
          Abb <- rep(log(a.var), p*ncol(xb))
          if(Ab.struct == "blockdiagonal" && Ab.diag.iter == 0){
            Abb<-c(Abb, rep(1e-3, p*ncol(xb)*(ncol(xb)-1)/2))
          }
        }else if(Ab.struct == "MNdiagonal" || Ab.struct == "MNunstructured" || (Ab.struct=="diagonalCL2" && Ab.diag.iter == 1) || (Ab.struct=="CL1" && Ab.diag.iter == 1) || (Ab.struct=="CL2" && Ab.diag.iter == 1)){
          Abstruc <- 1
          #matrix normal VA matrix
          Abb <- rep(log(a.var), ncol(xb)+p-1)  
          if(Ab.struct == "MNunstructured" && Ab.diag.iter == 0){
            Abb<-c(Abb, c(rep(1e-2, ncol(xb)*(ncol(xb)-1)/2)))
          }
          Abb<-c(Abb, rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
        }else if(Ab.struct == "diagonalCL2" || (Ab.struct=="unstructured" && Ab.diag.iter == 1)){
          Abstruc <- 2
          Abb <- c(rep(log(a.var), p*ncol(xb)),rep(1e-3, ncol(xb)*sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
        }else if(Ab.struct %in%c("CL1","diagonalCL1")){
          Abstruc <- 3
          Abb <- rep(log(a.var),sum(p*ncol(xb))+p-length(blocksp))
          if(Ab.struct=="CL1" && Ab.diag.iter == 0)Abb <- c(Abb, rep(1e-2, p*ncol(xb)*(ncol(xb)-1)/2)) # rest blockdiagonal
          Abb <- c(Abb, rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks))) # rest p*p
        }else if(Ab.struct %in%c("CL2")){
          Abstruc <- 4
          Abb <- rep(log(Lambda.start[2]), ncol(xb)-1+p*ncol(xb))# variances
          if(Ab.struct=="CL2" && Ab.diag.iter == 0)Abb <- c(Abb, rep(1e-3, ncol(xb)*(ncol(xb)-1)/2)) # rest blockdiagonal
          Abb <- c(Abb, rep(1e-3, sum(blocksp*Abranks*ncol(xb)-ncol(xb)*Abranks-ncol(xb)*Abranks*(Abranks-1)/2))) # rest p*p
        }else if(Ab.struct == "unstructured"){
          Abstruc <- 5
            Abb <- c(rep(log(a.var), p*ncol(xb)),rep(1e-3, sum(ncol(xb)*blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
        }
      }
      Abb <- pmin(pmax(Abb, log(1e-5)), log(Lambda.start[2]))

      }else{ Abb <- 0 }
    
      
  ### Specify parameter.list, data.list and map.list
    

    # For Laplace method, specify random parameters to randomp
    randomp= NULL #c("u","r0,"Br")
    randoml=c(0,0,0,0)
    
    # latent vars
    if(num.lv>0){
      u<-cbind(u)
      randomp <- c(randomp,"u")
    } else {
      u<-matrix(0)
      theta = 0; 
      lambda2 <- 0
      map.list$lambda = factor(NA)
      map.list$lambda2 = factor(NA)
      map.list$u = factor(NA) 
      map.list$Au = factor(NA) 
      map.list$sigmaLV = factor(NA)
    }
    if(num.lv.cor>0){
      if(!corWithinLV) {
        if(nrow(u) != nu){
          u=as.matrix((Matrix::t(dLV)%*%u/Matrix::colSums(dLV))[1:nu,, drop=FALSE])
        }
      }
    }

      ## Row effect settings
      if(nrow(dr)==n){
        randoml[1] <- 1
        randomp <- c(randomp,"r0r")
       
        if(any(cstrucn==4)){
          iter <- 1
          for(i in 1:length(cstrucn)){
            re <- cstrucn[i]
            if(re %in% c(1:3,7:9)) {
              # corAR1, corCS, corExp
              map.list$log_sigma[(iter):((iter+trmsize[1,i]) +1)] <- (iter):(iter+trmsize[1,i])
              iter <- iter + trmsize[1,i]+1
            } else if(re %in% c(-1,0,5, 6)){
              # ustruc, diag, propto, proptoustruc
              map.list$log_sigma[(iter):(iter+trmsize[1,i]-1)] <- (iter):(iter+trmsize[1,i]-1)
              iter <- iter + trmsize[1,i]
            } else if(re == 4){
              # corMatern
              map.list$log_sigma[(iter):((iter+trmsize[1,i]) +1)] <- c((iter):(iter+trmsize[1,i]), NA)
              iter <- iter + trmsize[1,i] + 2
              # map.list$log_sigma[(iter):(iter+1)] <- c(iter, NA)
              # iter <- iter + 2
            } else if(re == 10){
              # corMaternUstruc
              map.list$log_sigma[(iter):(iter+trmsize[1,i])] <- (iter):(iter+trmsize[1,i])
              iter <- iter + trmsize[1,i]
              map.list$log_sigma[iter+1] <- NA
              iter <- iter + 1
            }
          }
          map.list$log_sigma <- factor(map.list$log_sigma)
        }
        sigmanew <- NULL
        iter = 1 # keep track of # spatial structures
        for(i in 1:length(cstrucn)){
          re <- cstrucn[i]
          if(re %in% c(1,3)) {
            # corAR1, corCS
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]), 0)
          } else if(re %in% c(2)){
            # corExp
            sigmanew = c(sigmanew, log(sigma[1]),scaledc[[iter]])
            iter <- iter + 1
          } else if(re %in% c(4)){
            # corMatern
            sigmanew = c(sigmanew, log(sigma[1]),scaledc[[iter]])
            iter <- iter + 1
            # Fix matern smoothness by default
            sigmanew = c(sigmanew, log(MaternKappa))
          } else if(re == 5){
            # propto
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
          }else if(re == 0){
            # diag: one sigma per LHS covariate
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
          }
          
          # ustruc terms
          if(re %in% c(-1,6)){
            # ustruc, proptoustruc
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
          }else if(re == 7){
            # corAR1ustruc
            # variance parameters
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
            sigmanew = c(sigmanew, 0) # 1 parameter for AR correlation
          }else if(re == 9){
            # corCSustruc
            sigmanew = c(sigmanew, 0) # 1 parameter for CS
            # and variance parameters
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
          }else if(re == 8){
            # corExpustruc
            # variance parameters
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
            sigmanew = c(sigmanew, scaledc[[iter]]) # 1 spatial field parameter
            iter <- iter + 1
          }else if(re == 10){
            # corMaternustruc
            # variance parameters
            sigmanew = c(sigmanew, rep(log(sigma[1]), trmsize[1, i]))
            # Fix matern smoothness by default
            sigmanew = c(sigmanew, scaledc[[iter]], log(MaternKappa))
          }
        }
        sigma <- sigmanew
        if(any(cstrucn %in% c(-1, 6:10))){
          if(length(sigmaijr)!=nrow(csR)){
            sigmaijr <- rep(0, nrow(csR))
          }
          sigmaijr[csR[,1]!=csR[,2]] <- 1e-3
        }
      } else {
        sigma=0
        map.list$log_sigma <- factor(NA)
        map.list$lg_Ar <- factor(NA)
        sigmaijr = 0
        map.list$sigmaijr <- factor(NA)
      }
    
    # Random slopes
    if(!is.null(randomX)){
      randoml[2]=1
      randomp <- c(randomp,"Br")
      res$Br <- Br
      res$sigmaB <- sigmaB
    } else {
      map.list$Br = factor(NA)
      map.list$sigmaB = factor(NA)
      map.list$sigmaij = factor(NA)
      map.list$Abb = factor(NA)
    }
    if(quadratic==FALSE){
      map.list$lambda2 <- factor(NA)
    }
    
    ### family settings
    
    familyn <- NULL
    if(any(family == "poisson")) { familyn[family == "poisson"] <- 0}
    if(any(family %in% c("negative.binomial","negative.binomial1"))) { 
      familyn[family %in% c("negative.binomial","negative.binomial1")] <- 1
      if(any(family == "negative.binomial1"))extra[family == "negative.binomial1"]=1
    }
    if(any(family == "binomial")) { 
      familyn[family == "binomial"] <- 2
      if(any(link=="probit")) extra[family == "binomial" & link=="probit"]=1
      if(any(link=="cloglog"))extra[family == "binomial" & link=="cloglog"]=2
    }
    if(any(family == "gaussian")) {familyn[family == "gaussian"]=3}
    if(any(family == "gamma")) {familyn[family == "gamma"]=4}
    if(any(family == "tweedie")){ familyn[family == "tweedie"] =5}
    if(any(family == "ZIP")){familyn[family == "ZIP"] =6}
    if(any(family == "ordinal")) {
      familyn[family == "ordinal"]=7
      if(any(link=="probit"))extra[family == "ordinal" & link=="probit"]=1
      if(any(link=="cloglog"))extra[family == "ordinal" & link=="cloglog"]=2
    }
    if(any(family == "exponential")) {familyn[family == "exponential"] =8}
    if(any(family == "beta")){ 
      familyn[family == "beta"] =9
      if(any(link=="probit")) extra[family == "beta" & link=="probit"]=1
    }
    if(any(family == "betaH")){ # EVA
      familyn[family == "betaH"] = 10
      if(any(link=="probit")) extra[family == "betaH" & (link=="probit")]=1
    }
    if(any(family == "ZINB")){familyn[family == "ZINB"] =11}
    if(any(family == "orderedBeta")) {familyn[family == "orderedBeta"] =12;       
    if(any(link=="probit"))extra[family == "orderedBeta" & (link=="probit")]=1
    }    
    if(any(family == "ZIB")){
      familyn[family == "ZIB"] =13
      if(any(link=="probit")) extra[family == "ZIB" & (link=="probit")]=1
      if(any(link=="cloglog")) extra[family == "ZIB" & (link=="cloglog")]=2
    }
    if(any(family == "ZNIB")){
      familyn[family == "ZNIB"] =14
      if(any(link=="probit")) extra[family == "ZNIB" & (link=="probit")]=1
      if(any(link=="cloglog")) extra[family == "ZNIB" & (link=="cloglog")]=2
    }
    if(any(family == "beta.binomial")){
      familyn[family == "beta.binomial"] =15
      if(link=="probit") extra[family == "beta.binomial"]=1
      if(link=="cloglog") extra[family == "beta.binomial"]=2
    }
    ## To improve starting values for quadratic model
    if(starting.val!="zero" && start.struc != "LV" && quadratic == TRUE && num.lv>0 && method == "VA"){
      map.list2 <- map.list
      map.list2$r0r = factor(rep(NA, length(r0r)))
      map.list2$r0f = factor(rep(NA, length(r0f)))
      map.list2$sigmaijr = factor(rep(NA), length(sigmaijr))
      map.list2$b = factor(rep(NA, length(rbind(a))))
      map.list2$B = factor(rep(NA, length(B)))
      map.list2$Br = factor(rep(NA,length(Br)))
      map.list2$lambda = factor(rep(NA, length(theta)))
      map.list2$sigmaLV = factor(rep(NA, length(theta)))
      map.list2$u = factor(rep(NA, length(u)))
      map.list2$lg_phi = factor(rep(NA, length(phi)))
      map.list2$lg_phiZINB = factor(rep(NA, length(ZINBphi)))
      map.list2$sigmaB = factor(rep(NA,length(sigmaB)))
      map.list2$sigmaij = factor(rep(NA,length(sigmaij)))
      map.list2$log_sigma = factor(rep(NA, length(sigma)))
      map.list2$Au = factor(rep(NA, length(Au)))
      map.list2$lg_Ar = factor(rep(NA, length(lg_Ar)))
      map.list2$Abb = factor(rep(NA, length(Abb)))
      map.list2$zeta = factor(rep(NA, length(zeta)))
      map.list2$zetacutoff = factor(rep(NA, length(zetacutoff)))
      
      parameter.list = list(r0r = matrix(r0r), sigmaijr = sigmaijr, r0f = matrix(r0f), b = rbind(a), b_lv = matrix(0), sigmab_lv = 0, Ab_lv = 0, B=matrix(B), Br=Br, lambda = theta, lambda2 = t(lambda2), sigmaLV = (sigma.lv), u = u, lg_phi=log(phi), sigmaB=sigmaB, sigmaij=sigmaij, log_sigma=c(sigma), rho_lvc=rho_lvc, Au=Au, lg_Ar=lg_Ar, Abb=Abb, zeta=zeta, ePower = ePower, lg_phiZINB = log(ZINBphi)) #, scaledc=scaledc, bH=bH, thetaH = thetaH

      objr <- TMB::MakeADFun(
        data = list(y = y, x = Xd, x_lv = matrix(0), xr = xr, xb = xbD, xbS = xbSp, dr0 = dr, csR = csR, proptoMats = proptoMats, dLV = dLV, offset = offset, num_lv = num.lv, num_RR = 0, num_lv_c = 0, num_corlv=num.lv.cor, family=familyn, extra=extra, quadratic = 1, randomB = 0, method=switch(method, VA=0, EVA=2), model=1, random=randoml, zetastruc = ifelse(zeta.struc=="species",1,0), times = times, cstruc=cstrucn, cstruclv = cstruclvn, dc=dist, dc_lv = distLV, Astruc=Astruc, NN = NN, Ntrials = Ntrials, colMatBlocksI = blocks,  Abranks = Abranks, Abstruc = Abstruc, cs = cs, nncolMat = nncolMat, csb_lv = matrix(0)), silent=!trace,
        parameters = parameter.list, map = map.list2,
        inner.control=list(mgcmax = 1e+200),
        DLL = "gllvm", silent=TRUE)
      
      if(optimizer=="nlminb") {
        timeo <- system.time(optr <- try(suppressWarnings(nlminb(objr$par, objr$fn, objr$gr,control = list(rel.tol=reltol,iter.max=max.iter,eval.max=maxit, trace = optimizer.trace))),silent = TRUE), gcFirst = FALSE)
      }
      if(optimizer=="optim") {
        if(optim.method != "BFGS")
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = optim.method,control = list(maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
        else
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = "BFGS",control = list(reltol=reltol,maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
      }
      lambda2 <- matrix(optr$par, byrow = T, ncol = num.lv, nrow = p)
      
      if(inherits(optr,"try-error")) warning(optr[1]);
    }
    
    
    #### Call makeADFun
    
    if( (method %in% c("VA", "EVA")) && (num.lv>0 || (nrow(dr)==n) || !is.null(randomX) || any(family =="orderedBeta")) ){
      parameter.list <- list(r0r = matrix(r0r), sigmaijr = sigmaijr, r0f = matrix(r0f), b = rbind(a),  b_lv = matrix(0), sigmab_lv = 0, Ab_lv = 0, B=matrix(B), Br=Br, lambda = theta, lambda2 = t(lambda2), sigmaLV = (sigma.lv), u = u, lg_phi=log(phi), sigmaB=sigmaB, sigmaij=sigmaij, log_sigma=c(sigma), rho_lvc=rho_lvc, Au=Au, lg_Ar=lg_Ar, Abb=Abb, zeta=zeta, ePower = ePower, lg_phiZINB = log(ZINBphi)) #, scaledc=scaledc, bH=bH, thetaH = thetaH
      data.list <- list(y = y, x = Xd, x_lv = matrix(0), xr=xr, xb=xbD, xbS = xbSp, dr0 = dr, csR = csR, proptoMats = proptoMats, dLV = dLV, offset=offset, trmsize = trmsize, num_lv = num.lv, num_RR = 0, num_lv_c = 0, num_corlv=num.lv.cor, quadratic = ifelse(quadratic!=FALSE,1,0), randomB = 0, family=familyn, extra=extra, method=switch(method, VA=0, EVA=2), model=1, random=randoml, zetastruc = ifelse(zeta.struc=="species",1,0), times = matrix(times, nrow = 1), cstruc=cstrucn, cstruclv = cstruclvn, dc=dist, dc_lv = distLV, Astruc=Astruc, NN = NN, Ntrials = Ntrials, colMatBlocksI = blocks,  Abranks = Abranks, Abstruc = Abstruc, cs = cs, nncolMat = nncolMat, csb_lv = matrix(0), cw = corWithinLV*1, p_betaH = p_betaH)

      objr <- TMB::MakeADFun(
        data = data.list, silent=TRUE,
        parameters = parameter.list, map = map.list,
        inner.control=list(mgcmax = 1e+200),
        DLL = "gllvm")
      } else {
      Au=0; Abb=0; lg_Ar=0;
      map.list$Au <- map.list$Abb <- map.list$lg_Ar <- factor(NA)
      
      parameter.list = list(r0r = matrix(r0r), sigmaijr = sigmaijr, r0f = matrix(r0f), b = rbind(a), b_lv = matrix(0), sigmab_lv = 0, Ab_lv = 0, B=matrix(B), Br=Br, lambda = theta, lambda2 = t(lambda2), sigmaLV = (sigma.lv), u = u, lg_phi=log(phi), sigmaB=sigmaB, sigmaij=sigmaij, log_sigma=c(sigma), rho_lvc=rho_lvc, Au=Au, lg_Ar=lg_Ar, Abb=Abb, zeta=zeta, ePower = ePower, lg_phiZINB = log(ZINBphi)) #, scaledc=scaledc, thetaH = thetaH, bH=bH
      data.list <- list(y = y, x = Xd, x_lv = matrix(0), xr = xr, xb = xbD, xbS = xbSp, dr0 = dr, csR = csR, proptoMats = proptoMats, dLV = dLV, offset = offset, trmsize = trmsize, num_lv = num.lv, num_RR = 0, num_lv_c = 0, num_corlv=num.lv.cor, quadratic = 0, randomB = 0, family=familyn,extra=extra,method=1,model=1,random=randoml, zetastruc = ifelse(zeta.struc=="species",1,0), times = matrix(times, nrow = 1), cstruc=cstrucn, cstruclv = cstruclvn, dc=dist, dc_lv = distLV, Astruc=Astruc, NN = NN, Ntrials = Ntrials, colMatBlocksI = blocks,  Abranks = Abranks, Abstruc = Abstruc, cs = cs, nncolMat = nncolMat, csb_lv = matrix(0), cw = corWithinLV*1, p_betaH = p_betaH)

      if(any(family %in% c("ordinal"))){
        data.list$method = 0
      }
      
      objr <- TMB::MakeADFun(
        data = data.list, silent=!(trace&!is.null(randomp)),
        parameters = parameter.list, map = map.list,
        inner.control=list(mgcmax = 1e+200,tol10=0.01),
        random = randomp, DLL = "gllvm")
    }
    
    #### Fit model 
    if(!is.finite(objr$fn(objr$par))) warning("Starting values do not give finite starting point for log-likelihood.")
    if(any(!is.finite(objr$gr(objr$par)))) warning("Gradients are not finite with the starting values.")
    
    if(optimizer=="nlminb") {
      timeo <- system.time(optr <- try(suppressWarnings(nlminb(objr$par, objr$fn, objr$gr,control = list(rel.tol=reltol,iter.max=max.iter,eval.max=maxit, trace = optimizer.trace))),silent = TRUE), gcFirst = FALSE)
    }
    if(optimizer=="optim") {
      if(optim.method != "BFGS") # Due the memory issues, "BFGS" should not be used for Tweedie
        timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = optim.method,control = list(maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
      else
        timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = "BFGS",control = list(reltol=reltol,maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
    }
    if(inherits(optr,"try-error")) warning(optr[1]);
  
    ### Now diag.iter, improves the model fit sometimes
    
    if(diag.iter>0 && (!(Lambda.struc %in% c("diagonal", "diagU")) && (method %in% c("VA", "EVA")) && (num.lv>1) && !inherits(optr,"try-error") | ((nrow(dr)==n) & Ar.struc=="unstructured")) | ((Ab.diag.iter>0) && (!is.null(randomX) && Ab.struct%in%c("blockdiagonal","MNunstructured","unstructured","diagonalCL2","CL1","CL2")))){
      objr1 <- objr
      optr1 <- optr
      param1 <- optr$par
      nam <- names(param1)
      if(length(param1[nam=="b"])>0){ b1 <- matrix(param1[nam=="b"], ncol = p)} else {b1 <- rbind(rep(0,p))}
      
      if(length(param1[nam=="r0r"])>0){ r0r1 <- matrix(param1[nam=="r0r"]);
      if(any(cstruc %in% c("ustruc", "proptoustruc"))){sigmaijr1 <- param1[nam=="sigmaijr"]}else{sigmaijr1 <- sigmaijr}
      } else {r0r1 <- matrix(0);sigmaijr1<-0}
      if(length(param1[nam=="r0f"])>0){ r0f1 <- matrix(param1[nam=="r0f"])} else {r0f1 <- matrix(0)}
      if(nrow(dr)==n){
        log_sigma1 <- ifelse(param1[nam=="log_sigma"]==0,1e-3,param1[nam=="log_sigma"])
        if(!is.null(map.list$log_sigma)) {
          # We need to maintain the fixed parameter for Matern smoothness
          # Which is omitted in the optimiser
          log_sigma <- sigma
          log_sigma[!is.na(map.list$log_sigma)] <- log_sigma1[map.list$log_sigma[!is.na(map.list$log_sigma)]]
          log_sigma1 <- log_sigma
        }
        lg_Ar<- log(exp(param1[nam=="lg_Ar"][1:sum(trmsize[2,!(grepl("ustruc", cstruc) & cstruc != "ustruc")]*trmsize[1,!(grepl("ustruc", cstruc) & cstruc != "ustruc")], trmsize[1,(grepl("ustruc", cstruc) & cstruc != "ustruc")], trmsize[2,(grepl("ustruc", cstruc) & cstruc != "ustruc")]-sum((grepl("ustruc", cstruc) & cstruc != "ustruc")))])+1e-3)
        if(Ar.struc=="unstructured"){
          if(any(!(grepl("ustruc", cstruc)|cstruc == "diag"))){
            lg_Ar<-c(lg_Ar, rep(1e-3, sum(trmsize[2,!(grepl("ustruc", cstruc)|cstruc == "diag")]*trmsize[1,!(grepl("ustruc", cstruc)|cstruc == "diag")]*(trmsize[2,!(grepl("ustruc", cstruc)|cstruc == "diag")]*trmsize[1,!(grepl("ustruc", cstruc)|cstruc == "diag")]-1)/2)))  
          }
          # block diagonal for "unstructured" REs
          if(any(cstruc == "ustruc")){
            lg_Ar<-c(lg_Ar, rep(1e-3, sum(trmsize[2,cstruc %in% c("ustruc")]*trmsize[1,cstruc %in% c("ustruc")]*(trmsize[1,cstruc %in% c("ustruc")]-1)/2)))  
          }
          # kronecker
          if(any((grepl("ustruc", cstruc)&cstruc != "ustruc"))){
            lg_Ar<-c(lg_Ar, rep(1e-3, sum(trmsize[1,(grepl("ustruc", cstruc)&cstruc != "ustruc")]*(trmsize[1,(grepl("ustruc", cstruc)&cstruc != "ustruc")]-1)/2) + sum(trmsize[2,(grepl("ustruc", cstruc)&cstruc != "ustruc")]*(trmsize[2,(grepl("ustruc", cstruc)&cstruc != "ustruc")]-1)/2)))  
          }
        }
      } else {log_sigma1 = 0}
      
      B1 <- matrix(param1[nam=="B"])
      
      if(!is.null(randomX)) {
        Br1 <- matrix(param1[nam=="Br"], ncol(xb), p) #!!!
        sigmaB1 <- param1[nam=="sigmaB"]
        sigmaB1 <- ifelse(round(param1[nam=="sigmaB"],8)==0,1e-3,param1[nam=="sigmaB"])
        sigmaij1 <- param1[nam=="sigmaij"]*0
        if(ncol(cs)<2)sigmaij1 <- 0
        Abb <- param1[nam=="Abb"]
        
        if(Ab.diag.iter>0){
          if(Ab.struct=="blockdiagonal"){# "diagonal" was previous iteration
            Abb <- c(Abb, rep(1e-3, p*ncol(xb)*(ncol(xb)-1)/2))
          }else if(Ab.struct == "MNunstructured"){# "MNdiagonal" was previous iteration
            Abb<-c(Abb[1:(ncol(xb)+p-1)], c(rep(1e-2, ncol(xb)*(ncol(xb)-1)/2), rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks))))
          }else if(Ab.struct == "diagonalCL2"){# "MNdiagonal" was previous iteration
            Abstruc <- 2
            Abb <- c(rep(log(0.5), ncol(xb)*p),rep(1e-3, ncol(xb)*sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
          }else if(Ab.struct == "CL1"){# "MNdiagonal" was previous iteration
            Abstruc <- 3
            Abb <- c(rep(log(0.5), p*ncol(xb)+p-length(blocksp)), rep(1e-2, p*ncol(xb)*(ncol(xb)-1)/2), rep(1e-3, sum(blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks))) # rest blockdiagonal
          }else if(Ab.struct == "CL2"){# "MNdiagonal" was previous iteration
            Abstruc <- 4
            Abb <- c(rep(log(0.5), ncol(xb)-1+p*ncol(xb)), rep(1e-3, ncol(xb)*(ncol(xb)-1)/2), rep(1e-3, sum(blocksp*Abranks*ncol(xb)-ncol(xb)*Abranks-ncol(xb)*Abranks*(Abranks-1)/2)))
          }else if(Ab.struct == "unstructured"){# "diagonalCL2" was previous iteration
            Abstruc <- 5
            Abb <- c(Abb[1:(ncol(xb)*p)],rep(1e-3, sum(ncol(xb)*blocksp*Abranks-Abranks*(Abranks-1)/2-Abranks)))
          }else{
            Abb <- log(exp(param1[nam=="Abb"])+1e-3)
          }
        }
      } else {
        Br1 <- Br
        sigmaB1 <- sigmaB
        sigmaij1 <- sigmaij
      }
      if(num.lv>0) {
        lambda1 <- param1[nam=="lambda"]; 
        u1 <- matrix(param1[nam=="u"], nrow(u), num.lv)
        Au<- c(pmax(param1[nam=="Au"],log(1e-6)), rep(0,num.lv*(num.lv-1)/2*nrow(u1)))
        # Au<- c(pmax(param1[nam=="Au"],rep(log(1e-6), num.lv*nrow(u1))), rep(0,num.lv*(num.lv-1)/2*nrow(u1)))
        
        if (quadratic=="LV" | quadratic == T && start.struc == "LV"){
          lambda2 <- matrix(param1[nam == "lambda2"], byrow = T, ncol = num.lv, nrow = 1)#In this scenario we have estimated two quadratic coefficients before
        }else if(quadratic == T){
          lambda2 <- matrix(param1[nam == "lambda2"], byrow = T, ncol = num.lv, nrow = p)
        }
        
      } else {u1 <- u;lambda1<-lambda}
      if((num.lv)>0){sigma.lv1 <- param1[nam=="sigmaLV"]}else{sigma.lv1<-0}

      if(num.lv.cor>0){
        Au1<- c(param1[nam=="Au"])
        if(corWithinLV) {
          if(Lambda.struc == "unstructured" && Astruc==1) {
            Au1 <- c(pmax(Au1[1:(sum(times)*num.lv.cor)],log(1e-2)), rep(1e-3,sum(times*(times-1)/2)*num.lv.cor) )
          } else if(Lambda.struc == "bdNN" && Astruc==2){
            Au1 <- c(pmax(Au1[1:(sum(times)*num.lv.cor)],log(1e-2)), rep(1e-3,nrow(NN)*num.lv.cor) )
          } else if(Astruc==3) {
            Au1 <- c(log(exp(Au1[1:(sum(times))])+1e-2), rep(1e-3,sum(times*(times-1)/2)), Au1[-(1:sum(times))])
          } else if(Astruc==4) {
            Au1 <- c(log(exp(Au1[1:(sum(times))])+1e-2), rep(1e-3,nrow(NN)), Au1[-(1:sum(times))])
          }
        } else {
          if(Lambda.struc == "unstructured" && Astruc==1 & cstruclvn==0){
            Au1 <- c(pmax(Au1[1:(nu*num.lv.cor)],log(1e-2)), rep(1e-3, nu*num.lv.cor*(num.lv.cor-1)/2))
          } else  if(Astruc==1){
            Au1 <- c(pmax(Au1[1:(nu*num.lv.cor)],log(1e-2)), rep(1e-3, num.lv.cor*nu*(nu-1)/2) )
          } else  if(Astruc==2){
            Au1 <- c(pmax(Au1[1:(nu*num.lv.cor)],log(1e-2)), rep(1e-3,nrow(NN)*num.lv.cor) )
          } else  if(Astruc==3){
            Au1 <- c(log(exp(Au1[1:(nu)])+1e-2), rep(1e-3,sum(lower.tri(matrix(0,nu,nu)))), Au1[-(1:nu)])
          } else  if(Astruc==4){
            Au1 <- c(log(exp(Au1[1:(nu)])+1e-2), rep(1e-3,nrow(NN)), Au1[-(1:nu)])
          }
          
        }
        if(cstruclvn>0){
          if(cstruclvn %in% c(2,4)){ #cstruc=="corExp" || cstruc=="corMatern"
            if(num.lv.cor>0){
              rho_lvc <- matrix((param1[nam=="rho_lvc"])[map.list$rho_lvc],nrow(rho_lvc),ncol(rho_lvc)); 
              rho_lvc[is.na(rho_lvc)]=parameter.list$rho_lvc[is.na(rho_lvc)]
              # rho_lvc[is.na(rho_lvc)]=0 
            } #rho_lvc[-1]<- param1[nam=="rho_lvc"]
          } else {
            rho_lvc[1:length(rho_lvc)]<- param1[nam=="rho_lvc"]
          }
        }
      } else if((num.lv)>0) {
        Au1<- c(pmax(param1[nam=="Au"],rep(log(1e-6), (num.lv)*nrow(u1))), rep(0,(num.lv)*((num.lv)-1)/2*nrow(u1)))
      } else {Au1<-Au}
      
      if(num.lv==0) {lambda1 <- 0; }
      if(all(family %in% c("poisson","binomial","ordinal","exponential", "betaH", "orderedBeta")) && !any(family == "beta.binomial")){ lg_phi1 <- log(phi)} else {lg_phi1 <- param1[nam=="lg_phi"][map.list$lg_phi]} #cat(range(exp(param1[nam=="lg_phi"])),"\n")
      if(any(family %in% c("ZINB", "ZNIB"))){lg_phiZINB1 <- param1[nam=="lg_phiZINB"][map.list$lg_phiZINB]}else{lg_phiZINB1<-log(ZINBphi)}
      if(any(family=="tweedie") && is.null(Power)) ePower = param1[nam == "ePower"]

      if(any(family %in% c("ordinal","orderedBeta"))){
        zeta = objr1$env$parList()$zeta
      } else {
        zeta <- 0 
      }
      
      parameter.list <- list(r0r = r0r1, sigmaijr = sigmaijr1, r0f = r0f1, b = b1, b_lv = matrix(0), sigmab_lv = 0, Ab_lv = 0, B = B1, Br = Br1, lambda = lambda1, lambda2 = t(lambda2), sigmaLV = (sigma.lv1), u = u1, lg_phi=lg_phi1, sigmaB=sigmaB1, sigmaij=sigmaij1, log_sigma=log_sigma1, rho_lvc=rho_lvc, Au=Au1, lg_Ar=lg_Ar, Abb=Abb, zeta=zeta, ePower = ePower, lg_phiZINB = lg_phiZINB1) #, scaledc=scaledc, thetaH = thetaH, bH=bH

      data.list <- list(y = y, x = Xd, x_lv = matrix(0), xr = xr, xb = xbD, xbS = xbSp, dr0 = dr, csR = csR, proptoMats = proptoMats, dLV = dLV, offset = offset, trmsize = trmsize, num_lv = num.lv, num_RR = 0, num_lv_c = 0, num_corlv=num.lv.cor, quadratic = ifelse(quadratic!=FALSE&num.lv>0,1,0), randomB = 0,family=familyn, extra=extra, method=switch(method, VA=0, EVA=2), model=1, random=randoml, zetastruc = ifelse(zeta.struc=="species",1,0), times = matrix(times, nrow = 1), cstruc=cstrucn, cstruclv = cstruclvn, dc=dist, dc_lv = distLV, Astruc=Astruc, NN = NN, Ntrials = Ntrials, colMatBlocksI = blocks,  Abranks = Abranks, Abstruc = Abstruc, cs = cs, nncolMat = nncolMat, csb_lv = matrix(0), cw = corWithinLV*1, p_betaH = p_betaH)

      objr <- TMB::MakeADFun(
        data = data.list, silent=TRUE,
        parameters = parameter.list, map = map.list,
        inner.control=list(mgcmax = 1e+200),
        DLL = "gllvm")
      
      if(optimizer=="nlminb") {
        timeo <- system.time(optr <- try(suppressWarnings(nlminb(objr$par, objr$fn, objr$gr,control = list(rel.tol=reltol,iter.max=max.iter,eval.max=maxit, trace = optimizer.trace))),silent = TRUE), gcFirst = FALSE)
      }
      if(optimizer=="optim") {
        if(optim.method != "BFGS")
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = optim.method,control = list(maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
        else
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = "BFGS",control = list(reltol=reltol,maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
      }
      if(inherits(optr, "try-error")){optr <- optr1; objr <- objr1; Lambda.struc <- "diagonal"; out$Lambda.struc <- "diagonal"}
      
    }
    
    if(!inherits(optr,"try-error") && start.struc=="LV" && quadratic == TRUE && method == "VA"){
      objr1 <- objr
      optr1 <- optr
      param1 <- optr$par
      nam <- names(param1)
      if(length(param1[nam=="r0r"])>0){ r0r1 <- matrix(param1[nam=="r0r"])} else {r0r1 <- matrix(0)}
      if(length(param1[nam=="r0f"])>0){ r0f1 <- matrix(param1[nam=="r0f"])} else {r0f1 <- matrix(0)}
      if(nrow(dr)==n){
        log_sigma1 <- param1[nam=="log_sigma"]
        if(!is.null(map.list$log_sigma)) log_sigma1 = log_sigma1[map.list$log_sigma]
        lg_Ar<- param1[nam=="lg_Ar"]
      } else {log_sigma1 = 0}
      
      b1 <- matrix(param1[nam=="b"], ncol = p)
      B1 <- matrix(param1[nam=="B"])
      sigma.lv1 <- (param1[nam=="sigmaLV"])
      
      if(!is.null(randomX)) {
        Br1 <- matrix(param1[nam=="Br"], ncol(xb), p) #!!!
        sigmaB1 <- param1[nam=="sigmaB"]
        sigmaij1 <- param1[nam=="sigmaij"]*0
        Abb <- param1[nam=="Abb"]
      } else {
        Br1 <- Br
        sigmaB1 <- sigmaB
        sigmaij1 <- sigmaij
      }
      lambda1 <- param1[nam=="lambda"]; 
      u1 <- matrix(param1[nam=="u"],n,num.lv) 
      Au<- param1[nam=="Au"]
      lambda2 <- abs(matrix(param1[nam == "lambda2"], byrow = T, ncol = num.lv, nrow = p))
      
      if(any(family %in% c("poisson","binomial","ordinal","exponential"))){ lg_phi1 <- log(phi)} else {lg_phi1 <- param1[nam=="lg_phi"][map.list$lg_phi]}
      if(any(family %in% c("ZINB", "ZNIB"))){lg_phiZINB1 <- param1[nam=="lg_ZINBphi"][map.list$lg_phiZINB]}else{lg_phiZINB1<-log(ZINBphi)}
      
      if(any(family %in% c("ordinal","orderedBeta"))){
        zeta = objr1$env$parList()$zeta
      } else {
        zeta <- 0 
      }
      
        parameter.list = list(r0r = r0r1, sigmaijr = sigmaijr, r0f = r0f1, b = b1, b_lv = matrix(0), sigmab_lv = 0, Ab_lv = 0, B=B1, Br = Br1, lambda = lambda1, lambda2 = t(lambda2), sigmaLV = sigma.lv1, u = u1, lg_phi=lg_phi1, sigmaB=sigmaB1, sigmaij=sigmaij1, log_sigma=log_sigma1, rho_lvc=rho_lvc, Au=Au, lg_Ar=lg_Ar, Abb=Abb, zeta=zeta, ePower = ePower, lg_phiZINB = lg_phiZINB1) #, scaledc=scaledc, thetaH = thetaH, bH=bH

      data.list = list(y = y, x = Xd, x_lv = matrix(0), xr = xr, xb = xbD, xbS = xbSp, dr0 = dr, csR = csR, proptoMats = proptoMats, dLV = dLV, offset = offset, trmsize = trmsize, num_lv = num.lv, num_RR = 0, num_lv_c = 0, quadratic = 1, randomB = 0, family=familyn, extra=extra, method=switch(method, VA=0, EVA=2), model=1, random=randoml, zetastruc = ifelse(zeta.struc=="species",1,0), times = matrix(times, nrow = 1), cstruc=cstrucn, cstruclv = cstruclvn, dc=dist, dc_lv = distLV, Astruc=Astruc, NN = NN, Ntrials = Ntrials, colMatBlocksI = blocks,  Abranks = Abranks, Abstruc = Abstruc, cs = cs, nncolMat = nncolMat, csb_lv = matrix(0), cw = corWithinLV*1, p_betaH = p_betaH)

      objr <- TMB::MakeADFun(
        data = data.list, silent=TRUE,
        parameters = parameter.list, map = map.list,
        inner.control=list(mgcmax = 1e+200),
        DLL = "gllvm")
      
      if(optimizer=="nlminb") {
        timeo <- system.time(optr <- try(suppressWarnings(nlminb(objr$par, objr$fn, objr$gr,control = list(rel.tol=reltol,iter.max=max.iter,eval.max=maxit, trace = optimizer.trace))),silent = TRUE), gcFirst = FALSE)
      }
      if(optimizer=="optim") {
        if(optim.method != "BFGS")
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = optim.method, control = list(maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
        else
          timeo <- system.time(optr <- try(optim(objr$par, objr$fn, objr$gr,method = "BFGS", control = list(reltol=reltol,maxit=maxit, trace = optimizer.trace),hessian = FALSE),silent = TRUE), gcFirst = FALSE)
      }
      
      # quick check to see if something actually happened
      flag <- 1
      if(all(round(lambda2,0)==round(matrix(abs(optr$par[names(optr$par)=="lambda2"]),byrow=T,ncol=num.lv,nrow=p),0))){
        flag <- 0
        warning("Full quadratic model did not properly converge or all quadratic coefficients are close to zero. Try changing 'start.struc' in 'control.start'. /n")
      }
      if(inherits(optr, "try-error") || flag == 0){optr <- optr1; objr <- objr1; quadratic <- "LV";}
      
    }
    
    
    #### Extract estimated values
    
    param <- objr$env$last.par.best
    if(any(family %in% phi_family)) {
      phis <- exp(param[names(param)=="lg_phi"])[map.list$lg_phi]
      if(any(family %in% c("ZINB", "ZNIB")))ZINBphis <- exp(param[names(param)=="lg_phiZINB"])[map.list$lg_phiZINB]
      if(any(family %in% c("ZIP","ZINB", "ZIB"))) {
        lp0 <- param[names(param)=="lg_phi"][map.list$lg_phi]; out$lp0[family %in% c("ZIP","ZINB", "ZIB")] <- lp0[family %in% c("ZIP","ZINB", "ZIB")]
        phis[family %in% c("ZIP","ZINB", "ZIB")] <- (exp(lp0)/(1+exp(lp0)))[family %in% c("ZIP","ZINB", "ZIB")];
      }
      if(any(family %in% c("ZNIB"))) {
        lp0 <- param[names(param)=="lg_phi"][map.list$lg_phi]; out$lp0[family %in% c("ZNIB")] <- lp0[family %in% c("ZNIB")]
        phis[family %in% c("ZNIB")] <- exp(lp0)[family %in% c("ZNIB")]
      }
      if(any(family=="tweedie") && is.null(Power)){
        Power = exp(param[names(param)=="ePower"])/(1+exp(param[names(param)=="ePower"]))+1
      }
      
      
      
    }

    if(any(family %in% c("ordinal", "orderedBeta"))) {
      zetas = objr$env$parList()$zeta
      # zetas <- param[names(param)=="zeta"]
      if(any(family == "ordinal")){
        K = max(y00,na.rm=TRUE)-min(y00,na.rm=TRUE)
      } else {
        K = 2
      }
      
      if(zeta.struc =="common") {
        zetanew <- NULL
        if(any(family%in%c("orderedBeta"))){
          zetanew <- c(zetanew, zetas[1], zetas[1] + exp(zetas[2]))
          names(zetanew) <- c("cutoff0","cutoff1")
        }
        if(any(family%in%c("ordinal"))){
          zetanew <- c(zetanew, 0,cumsum(exp(zetas[!zetaO])))
          names(zetanew)[(sum(zetaO)+1):length(zetanew)] <- paste(min(y00,na.rm=TRUE):(max(y00,na.rm=TRUE)-1),"|",(min(y00,na.rm=TRUE)+1):max(y00,na.rm=TRUE),sep="")
          # zetanew <- c(0,zetas)
          # names(zetanew) <- paste(min(y00):(max(y00)-1),"|",(min(y00)+1):max(y00),sep="")
        }
      } else if(zeta.struc =="species") {
        zetanew <- matrix(NA,nrow=p,ncol=K)
        idx<-0
        o_ind <- c(1:p)[family%in%c("ordinal", "orderedBeta")]
        for (j in o_ind) {
          if(family[j]=="ordinal"){
            zetanew[j,1] <- 0 
            k<-max(y[,j],na.rm=TRUE)-2
            if(k>0){
              for(l in 1:k){
                zetanew[j,l+1]<-zetas[idx+l]
              } 
            }
            zetanew[j,] <- c(0, cumsum(exp(zetanew[j,-1])))
            idx<-idx+k
          } else {
            zetanew[j,1:2] <- c(zetas[idx +1], zetas[idx +1] + exp(zetas[idx +2]))
            idx<-idx+2
          }
        } # end for j
        row.names(zetanew) <- colnames(y); 
        if(any(family%in%c("ordinal"))){
          colnames(zetanew) <- paste(min(y00,na.rm=TRUE):(max(y00,na.rm=TRUE)-1),"|",(min(y00,na.rm=TRUE)+1):max(y00,na.rm=TRUE),sep="")
        } else {
          colnames(zetanew) <- c("cutoff0","cutoff1")
        }
      }
      
      zetas<-zetanew
      out$zeta.struc = zeta.struc
    }

    bi<-names(param)=="b"
    Bi<-names(param)=="B"
    li<-names(param)=="lambda"
    si <- names(param)=="sigmaLV"
    li2 <- names(param)=="lambda2"
    ui<-names(param)=="u"
    
    if(num.lv.cor > 0){ # Correlated latent variables
      # if(corWithinLV){
      #   lvs<-(matrix(param[ui],n,num.lv.cor))
      # } else {
        lvs = matrix(param[ui],nu,num.lv.cor)
        rownames(lvs) =colnames(dLV)
        # lvs = dLV%*%matrix(param[ui],nu,num.lv.cor)
      # }
      sigma.lv <- abs(param[si])
      theta <- matrix(0,p,num.lv.cor)
      if(num.lv.cor>1){
        diag(theta)<- 1 #sigma.lv 
      } else if(num.lv.cor==1) {
        theta[1,1]<- 1 #sigma.lv[1]
      }
      
      if(p>1) {
        theta[lower.tri(theta[,1:num.lv.cor,drop=F],diag=FALSE)] <- param[li];
      } else {
        theta <- as.matrix(1)
      }
      rho_lvc = param[names(param)=="rho_lvc"]
      if((cstruclvn %in% c(1,3))) rho.lv<- param[names(param)=="rho_lvc"] / sqrt(1.0 + param[names(param)=="rho_lvc"]^2);
      if((cstruclvn %in% c(2,4))){ 
        rho.lv<- exp(param[names(param)=="rho_lvc"]);
        # scaledc<- exp(param[names(param)=="scaledc"]);
      }
    } else if(num.lv > 0){
      sigma.lv <- abs(param[si])
      lvs <- (matrix(param[ui],n,num.lv))
      theta <- matrix(0,p,num.lv)
      diag(theta)<-1
      
      if(p>1) {
        theta[lower.tri(theta,diag=F)] <- param[li];
        if(quadratic!=FALSE){
          theta<-cbind(theta,matrix(-param[li2]^2,ncol=num.lv,nrow=p,byrow=T))
        }
      } else {theta <- c(as.matrix(1),-param[li2]^2)}
      # diag(theta) <- exp(diag(theta))#!!!
    }
    
    if((nrow(dr) ==n) || (nrow(xr) == n)) {
      rir = names(param)=="r0r"
      rif = names(param)=="r0f"
      sir = names(param)=="sigmaijr"
      
      if(nrow(dr)==n){
        row.params.random <- param[rir]
        sigma = param[names(param)=="log_sigma"]
        sigmaijr = param[sir]
        
      }
      if(nrow(xr)==n){
        row.params.fixed <- param[rif]
      }
    }
    
    if(!is.null(randomX)){
      Bri <- names(param)=="Br"
      Br <- matrix(param[Bri],ncol(xb),p)
      Sri <- names(param)=="sigmaB"
      L <- diag(ncol(xb))
      if(ncol(xb)>1){
        sigmaB <- param[Sri]
        if(rhoSP){
          rho.sp = exp(-exp(tail(sigmaB, ifelse(colMat.rho.struct=="single",1,ncol(xb)))))
          if(nrow(nncolMat)<p)rho.sp = pmax(rho.sp, 1e-12)
          sigmaB <- head(sigmaB,-ifelse(colMat.rho.struct=="single",1,ncol(xb)))
        }
        sigmaB <- diag(exp(sigmaB), length(sigmaB))
        Srij <- names(param)=="sigmaij"
        Sr <- param[Srij]
        if(ncol(cs)==2){
          sigmaij <- rep(0,(ncol(xb)^2-ncol(xb))/2)
            for(i in 1:nrow(cs)){
              sigmaij[(cs[i,2] - 1) * (2*ncol(xb) - cs[i,2]) / 2 + (cs[i,1] - cs[i,2])] = Sr[i]
            }
          Sr <- sigmaij
          L <- constructL(Sr)
          D <- L%*%t(L)
        }else{
          D <- diag(ncol(xb))
        }

      } else{
        D <- 1
        sigmaB <- param[Sri]
        if(rhoSP){
          rho.sp = exp(-exp(tail(sigmaB, ifelse(colMat.rho.struct=="single",1,ncol(xb)))))
          if(nrow(nncolMat)<p)rho.sp = pmax(rho.sp, 1e-12)
          sigmaB <- head(sigmaB,-ifelse(colMat.rho.struct=="single",1,ncol(xb)))
        }
        sigmaB <- (exp(sigmaB))
      }
      sigmaB = sigmaB%*%D%*%sigmaB
      sigmaB_ <- cov2cor(sigmaB)
      # sigmaB <- sigmaB%*%sigmaB_%*%t(sigmaB)
      
    }
    
    beta0 <- param[bi]
    if(beta0com)beta0 <- beta0[map.list$b]
    B <- param[Bi]
    # if(family %in% "betaH"){
    #   bHi <- names(param)=="bH"
    #   betaH <- (param[bHi])
    #   if(num.lv>0) {
    #     thetaH[!is.na(map.list$thetaH)] <- param[names(param)=="thetaH"]
    #   }
    # }
    
    cn<-colnames(Xd)
    new.loglik<-objr$env$value.best[1]
    
    
    if(!inherits(optr, "try-error")){
      objrFinal <- objr1 <- objr; optrFinal <- optr1 <- optr;n.i.i<-0;
      out$logL <- objrFinal$env$value.best[1]
      if(num.lv > 0) {
        out$lvs <- lvs
        out$params$theta <- theta
        if(num.lv>0)out$params$sigma.lv  <- sigma.lv
        if(nrow(out$lvs)==nrow(out$y)) rownames(out$lvs) <- rownames(out$y);
        rownames(out$params$theta) <- colnames(out$y)
        if(quadratic==FALSE)colnames(out$params$theta) <- colnames(out$lvs) <- paste("LV", 1:num.lv, sep="");
        if(quadratic!=FALSE){
          colnames(out$lvs) <- paste("LV", 1:num.lv, sep="");
          colnames(out$params$theta)<- c(paste("LV", 1:num.lv, sep=""),paste("LV", 1:num.lv, "^2",sep=""));
        }
        names(out$params$sigma.lv) <-  paste("LV", 1:num.lv, sep="");
      }
      names(beta0) <- colnames(out$y); 
      # if(!beta0com) names(beta0) <- colnames(out$y); 
      # if(beta0com) names(beta0) <- "Community intercept";
      out$params$beta0 <- beta0;
      out$params$B <- B; names(out$params$B)=colnames(Xd)
      
      # row params
      if((nrow(dr)==n) || (nrow(xr == n))) {
        if(nrow(dr)==n){ 
          out$dr=dr
          iter = 1 # keep track of index
          for(re in 1:length(cstrucn)){
            if(cstrucn[re] %in% c(0,-1, 5, 6)){
              # diag, ustruc, propto, proptoustruc
              sigma[iter:(iter+trmsize[1,re]-1)] <- exp(sigma[iter:(iter+trmsize[1,re]-1)])
              # parse labels
              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]
              
              names(sigma)[iter:(iter+trmsize[1,re]-1)] <- paste0(LHS, "|", deparse(RHS))
              
              iter <- iter + trmsize[1,re]
            }else if(cstrucn[re] %in% c(1,3)) {
              # corAR1, corCS
              sigma[iter] <- exp(sigma[iter])
              names(sigma)[iter] = colnames(trmsize)[re]
              names(sigma)[iter+1] = paste0(colnames(trmsize)[re],".rho")
              sigma[iter+1] <- sigma[iter+1] / sqrt(1.0 + sigma[iter+1]^2);
              iter <- iter +2
            } else if(cstrucn[re] %in% c(2)){
              # corExp
              sigma[iter:(iter+1)] <- exp(sigma[iter:(iter+1)])
              names(sigma)[iter] = paste0(colnames(trmsize)[re],".Scale")
              names(sigma)[iter+1] = colnames(trmsize)[re]
              iter <- iter + 2
            } else if(cstrucn[re] %in% c(4)){
              # corMatern
              # sigma[iter:(iter+2)] <- exp(sigma[iter:(iter+2)]) # maternKappa fixed
              sigma[iter:(iter+1)] <- exp(sigma[iter:(iter+1)])
              names(sigma)[iter] = paste0(colnames(trmsize)[re],".Scale")
              names(sigma)[iter+1] = colnames(trmsize)[re]
              iter <- iter + 2
              # Matern smoothness
              # names(sigma)[iter+1] = "Matern kappa"
              # iter <- iter +1
            } 
            
            # other ustrucs
            if(cstrucn[re] == 7){
              sigma[iter:(iter+trmsize[1,re]-1)] <- exp(sigma[iter:(iter+trmsize[1,re]-1)])
              # parse labels
              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]
              
              names(sigma)[iter:(iter+trmsize[1,re]-1)] <- paste0(LHS, "|", deparse(RHS))
              
              iter <- iter + trmsize[1,re]
              sigma[iter] <- exp(sigma[iter])
              names(sigma)[iter] <- paste0(colnames(trmsize)[re],".rho")
            }else if(cstrucn[re] == 9){
              sigma[iter:(iter+trmsize[1,re]-1)] <- exp(sigma[iter:(iter+trmsize[1,re]-1)])
              # parse labels
              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]
              
              names(sigma)[iter:(iter+trmsize[1,re]-1)] <- paste0(LHS, "|", deparse(RHS))
              
              iter <- iter + trmsize[1,re]
              sigma[iter] <- exp(sigma[iter])
              names(sigma)[iter] <-paste0(colnames(trmsize)[re],".rho")
              iter <- iter + 1
            }else if(cstrucn[re] == 8){
              sigma[iter:(iter+trmsize[1,re]-1)] <- exp(sigma[iter:(iter+trmsize[1,re]-1)])
              # parse labels
              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]
              
              names(sigma)[iter:(iter+trmsize[1,re]-1)] <- paste0(LHS, "|", deparse(RHS))
              
              iter <- iter + trmsize[1,re]
              sigma[iter] <- exp(sigma[iter])
              names(sigma)[iter] <- paste0(colnames(trmsize)[re],".Scale")
              iter <- iter + 1
            }else if(cstrucn[re] == 9){
              sigma[iter:(iter+trmsize[1,re]-1)] <- exp(sigma[iter:(iter+trmsize[1,re]-1)])
              # parse labels
              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]
              
              names(sigma)[iter:(iter+trmsize[1,re]-1)] <- paste0(LHS, "|", deparse(RHS))
              
              iter <- iter + trmsize[1,re]
              sigma[iter] <- exp(sigma[iter])
              names(sigma)[iter] <-paste0(colnames(trmsize)[re],".Scale")
              iter <- iter + 1
            }
          }
          out$params$sigma=sigma; 
          out$params$row.params.random <- row.params.random; 
          if(ncol(csR)>1){
            ustruc.terms <- which(cstrucn%in%c(-1,6:10))
            D = vector("list", length=length(ustruc.terms))

            ucount = 1
            for(re_i in seq_along(ustruc.terms)){
              re <- ustruc.terms[re_i]
              sigmaij <- rep(0,(trmsize[1,re]^2-trmsize[1,re])/2)
              for(i in 1:length(sigmaij)){
                sigmaij[(csR[ucount,1]-1) * (csR[ucount,1] - 2) / 2 + csR[ucount,2]] = sigmaijr[ucount]
                ucount = ucount + 1
              }
              L <- constructL(sigmaij)
              D[[re_i]] <- L%*%t(L)

              form <- parse(text = colnames(trmsize)[re])[[1]]
              trm <- terms(as.formula(bquote(~ .(substitute(foo, list(foo=form))[[2]]))))
              LHS <- labels(trm)
              if(attr(trm, "intercept"))LHS <- c("(Intercept)", LHS)
              RHS <- form[[3]]

              colnames(D[[re_i]]) <- row.names(D[[re_i]]) <- paste0(LHS, "|", deparse(RHS))
            }
            
            out$params$sigmaijr=as.matrix(Matrix::bdiag(D))
            
          }
          try(names(out$params$row.params.random) <- colnames(dr), silent = TRUE)
          # if((rstruc ==2 | (rstruc == 1)) & (cstrucn %in% c(1,2,3,4))){ 
          #   out$params$rho <- rho
          #   names(out$params$rho)="rho"
          #   # if(cstrucn %in% c(2,4)){ out$params$scaledc=scaledc}
          # }
          # if((num.lv+num.lv.c)>1 && dependent.row) names(out$params$sigma) <- paste("sigma",c("",1:(num.lv+num.lv.c)), sep = "")
        }
        if(nrow(xr)==n){
          out$params$row.params.fixed <- row.params.fixed
          try(names(out$params$row.params.fixed) <- colnames(xr), silent = TRUE)
        }
        
      }
      
      # LV correlation matrix parameters
      if(num.lv.cor>0 & cstruclvn>0){
        out$params$rho.lv <- rho.lv; 
        if(cstruclvn %in% c(2,4)){ 
          names(out$params$rho.lv) <- paste("rho.lv",1:length(out$params$rho.lv), sep = "") #[!is.na(map.list$sigma_lvc)]
        } else if(!is.null(rho.lv)){
          names(out$params$rho.lv) <- paste("rho.lv",1:length(out$params$rho.lv), sep = "") 
        }
      }
      
      # if(family %in% "betaH"){
      #   out$params$betaH <- betaH;
      #   names(out$params$betaH)=cn; #colnames(Xd)
      #   if(num.lv>0) {
      #     out$params$thetaH <- thetaH
      #   }      
      # }
      
      # Dispersion parameters
      if(any(family %in% c("negative.binomial","negative.binomial1"))) {
        out$params$inv.phi[family %in% c("negative.binomial","negative.binomial1")] <- phis[family %in% c("negative.binomial","negative.binomial1")];
        out$params$phi[family %in% c("negative.binomial","negative.binomial1")] <- 1/phis[family %in% c("negative.binomial","negative.binomial1")];
        names(out$params$phi) <- colnames(y);
        if(!is.null(names(disp.group))){
          try(names(out$params$phi) <- names(disp.group),silent=T)
        }
        names(out$params$inv.phi) <-  names(out$params$phi)
      }

      if(any(family %in% c(shape_family, "tweedie", "ZIP","ZINB","ZIB", "ZNIB", "beta.binomial"))) {
        out$params$phi[family %in% c(shape_family, "tweedie", "ZIP","ZINB","ZIB", "ZNIB", "beta.binomial")] <- phis[family %in% c(shape_family, "tweedie", "ZIP","ZINB","ZIB", "ZNIB", "beta.binomial")];
        names(out$params$phi) <- colnames(y);
        if(!is.null(names(disp.group))){
          try(names(out$params$phi) <- names(disp.group),silent=T)
        }
      }
      
      if(any(family %in% c("ZINB"))) {
        out$params$ZINB.inv.phi[family %in% c("ZINB")] <- ZINBphis[family %in% c("ZINB")];
        out$params$ZINB.phi[family %in% c("ZINB")] <- 1/ZINBphis[family %in% c("ZINB")];
        names(out$params$ZINB.phi) <- colnames(y);
        if(!is.null(names(disp.group))){
          try(names(out$params$ZINB.phi) <- names(map.list$lg_phiZINB),silent=T)
        }
        names(out$params$ZINB.inv.phi) <-  names(out$params$ZINB.phi)
      }
      if(any(family %in% c("ZNIB"))) {
        out$params$ZINB.phi[family %in% c("ZNIB")] <- ZINBphis[family %in% c("ZNIB")];
        names(out$params$ZINB.phi) <- colnames(y);
        if(!is.null(names(disp.group))){
          try(names(out$params$ZINB.phi) <- names(map.list$lg_phiZINB),silent=T)
        }
      }
      
      if (any(family %in% c("ordinal", "orderedBeta"))) {
        out$params$zeta <- zetas
      }

      if(!is.null(randomX)){
        out$params$Br <- Br
        out$params$sigmaB <- sigmaB
        if(rhoSP){
        if(colMat.rho.struct == "term"){
          names(rho.sp) <- colnames(xb)
        }else{
          names(rho.sp) <- NULL
        }
        out$params$rho.sp <- rho.sp
        }
        out$corr <- sigmaB_ #!!!!
        rownames(out$params$Br) <- rownames(out$params$sigmaB) <- colnames(out$params$sigmaB) <- colnames(xb)
        colnames(out$params$Br) <- colnames(y)
      }
      if(any(family %in% c("binomial", "beta", "ordinal", "betaH", "orderedBeta"))) out$link <- link;
      out$time <- timeo
      out$start <- res
      if(any(family == "tweedie")) out$Power = Power
      
      pars <- optr$par
      
      ## Collect VA covariances
      if((method %in% c("VA", "EVA"))){
        param <- objr$env$last.par.best
        
        if(num.lv.cor>0 && !corWithinLV){
          Au <- param[names(param)=="Au"]
          AQ <- NULL
          
          if(cstruclvn==0){
            A <- array(0, dim=c(nu, num.lv.cor, num.lv.cor))
            for (d in 1:(num.lv.cor)){
              for(i in 1:nu){
                A[i,d,d] <- exp(Au[(d-1)*nu+i]);
              }
            }
            if(Astruc>0 & (length(Au)>((num.lv.cor)*nu))){ # var cov Unstructured
              k=0;
              for (d in  1:num.lv.cor){
                r=d+1
                while (r <= num.lv.cor){
                  for(i in 1:nu){
                    A[i,r,d]=Au[nu*num.lv.cor+k*nu+i];
                  }
                  k=k+1; r=r+1
                }}
            }
            
            for(i in 1:nu){
              A[i,,] <- A[i,,]%*%t(A[i,,])
            }
          } else {
            # A <- array(0, dim=c(nu, nu, num.lv.cor))
            if(Astruc<3){
              nMax<- num.lv.cor
            } else {
              nMax<- 1
            }
            A <- array(0, dim=c(nu, nu, nMax))
            
            if(Astruc<3) {
              Au <- param[names(param)=="Au"]
              # Au <- exp(param[names(param)=="Au"])^2
              for (d in 1:(num.lv.cor)){
                A[,,d] <- diag(exp(Au[(d-1)*nu+1:nu]),nu,nu)
                
                k=0;
                if((Astruc==1) & (length(Au) > nu*num.lv.cor) ){ # unstructured variational covariance
                  for (i in 1:(nu-1)){
                    for (r in (i+1):nu){
                      A[r,i,d]=Au[nu*num.lv.cor+k*num.lv.cor+d];
                      k=k+1;
                    }
                  }
                } else if((Astruc==2) & (length(Au) > nu*num.lv.cor)) { # bdNN variational covariance
                  arank = nrow(NN);
                  for (r in  1:arank){
                    A[NN[r,1],NN[r,2],d]=Au[nu*num.lv.cor+k*num.lv.cor+d];
                    k=k+1;
                  }
                }
                A[,,d]=A[,,d]%*%t(A[,,d])
              }
              
            } else {
              # Alvm <- array(objr$report()$Alvm, dim=c(nu, nu, nMax))
              for (d in 1:nMax) {
                if(Astruc %in% c(3,4)){
                  A[,,d] <- objr$report()$Alvm
                  # A[,,d] <- Alvm #%*%t(Alvm)
                } 
                # else {
                #   A[,,d] <- Alvm[,,d]%*%t(Alvm[,,d])
                # }
              }
            }
            if(Astruc %in% c(3,4)){
              AQ <- matrix(0,num.lv.cor,num.lv.cor)
              AQ <- objr$report()$AQ
              # AQ<-AQ%*%t(AQ)
            }
            
            # for(d in 1:nMax){ #num.lv.cor
            #   A[,,d] <- A[,,d]%*%t(A[,,d])
            # }
          }
          out$A <- A
          out$AQ <- AQ
          
        } else if(num.lv.cor>0 && corWithinLV){
          Au <- param[names(param)=="Au"]
          # A <- array(0, dim=c(times*nu,times*nu,num.lv.cor))
          if(Astruc<3){ 
            nMax<- num.lv.cor
          } else {
            nMax<- 1
          }
          A <- array(0, dim=c(sum(times), sum(times), nMax))
          # Alvm <- objr$report()$Alvm
          
          AQ <- NULL
          
          for (q in 1:nMax) {
            # Diagonal, common for all
            for (i in  1:sum(times)){
              A[i,i,q]=exp(Au[(q-1)*sum(times)+i]);
            }
            if(Astruc>0){#var cov
              k=0;
              if(Astruc %in% c(1,3)){ # var cov struct unstructured/UNN
                itind=0
                for(i in 1:length(times)){
                  for (d in 1:times[i]){
                    r=d+1
                    while (r<=(times[i])){
                      A[itind+r,itind+d,q]=Au[sum(times)*nMax+k*nMax+q];
                      k=k+1; r=r+1
                    }
                  }
                  itind = itind + times[i]
                }
              } else if(Astruc %in% c(2,4)) { # var cov struct NN
                arank = nrow(NN);
                for (r in (1:arank)){
                  A[NN[r,1],NN[r,2],q]=Au[sum(times)*nMax+k*nMax+q];
                  k=k+1;
                }
              }
            }
            A[,,q] <- A[,,q]%*%t(A[,,q])
          }
          
          if(Astruc %in% c(3,4)){
            AQ <- matrix(0,num.lv.cor,num.lv.cor)
            AQ <- objr$report()$AQ
            AQ<-AQ%*%t(AQ)
          }
          
          
          out$AQ <- AQ
          out$A <- A
          
        } else if(nlvr>0){
          param <- objr$env$last.par.best
          A <- array(0, dim=c(n, nlvr, nlvr))
 
          if(num.lv>0){
            Au <- param[names(param)=="Au"]
            for (d in 1:num.lv){
              for(i in 1:n){
                A[i,(nlvr-num.lv)+ d,(nlvr-num.lv)+ d] <- exp(Au[(d-1)*n+i]);
              }
            }
            if(length(Au) > num.lv*n){
              k <- 0;
              for (c1 in 1:num.lv){
                r <- c1 + 1;
                while (r <= num.lv){
                  for(i in 1:n){
                    A[i,(nlvr-num.lv)+ r,(nlvr-num.lv)+ c1] <- Au[num.lv*n+k*n+i];
                    # A[i,c1,r] <- A[i,r,c1];
                  }
                  k <- k+1; r <- r+1;
                }
              }
            }
            for(i in 1:n){
              A[i,,] <- A[i,,]%*%t(A[i,,])
            }
            out$A <- A
          } else {
            out$Ar <- A
          }
        }
        
        if(nrow(dr)==n){
          lg_Ar <- param[names(param)=="lg_Ar"]
          Ar <- vector("list", ncol(trmsize))
          sdtot <- sum(trmsize[2,!grepl("ustruc", cstruc)|cstruc=="ustruc"]*trmsize[1,!grepl("ustruc", cstruc)|cstruc=="ustruc"], trmsize[2, grepl("ustruc", cstruc)&cstruc!="ustruc"], trmsize[1,grepl("ustruc", cstruc)&cstruc!="ustruc"] -sum(grepl("ustruc", cstruc)&cstruc!="ustruc"))
          Ar.sds <- exp((lg_Ar)[1:sdtot])
          lg_Ar <- lg_Ar[-c(1:sdtot)]
          
          for(re in 1:ncol(trmsize)){
            if(!(grepl("ustruc", cstruc[re])|cstruc[re] == "ustruc")){
              Ar[[re]] <- diag(Ar.sds[1:(trmsize[2,re]*trmsize[1,re])])
              Ar.sds <- Ar.sds[-c(1:(trmsize[2,re]*trmsize[1,re]))]
            }else if(cstruc[re] == "ustruc"){
              for(i in 1:trmsize[2,re]){
                Ar[[re]][[i]] <- diag(Ar.sds[1:trmsize[1,re]])
                Ar.sds <- Ar.sds[-c(1:trmsize[1,re])]
              }
            }else if(grepl("ustruc", cstruc[re])){
              Ar[[re]][[1]] <- diag(Ar.sds[1:trmsize[1,re]])
              Ar.sds <- Ar.sds[-c(1:trmsize[1,re])]
              Ar[[re]][[2]] <- diag(c(1,Ar.sds[1:c(trmsize[2,re]-1)]))
              Ar.sds <- Ar.sds[-c(1:(trmsize[2,re]-1))]
            }
          }
          if(Ar.struc == "unstructured"){
            if(length(lg_Ar)>0){
              k=1;
              for(re in 1:ncol(trmsize)){
                if(!grepl("ustruc", cstruc[re])&cstruc[re]!="diag"){
                  for(d in 1:(trmsize[2,re]*trmsize[1,re]-1)){
                    for(r in (d+1):(trmsize[2,re]*trmsize[1,re])){
                      Ar[[re]][r,d] = lg_Ar[k];
                      k=k+1;
                    }}
                }else if(cstruc[re] == "ustruc"){ # blockdiagonal
                  for(c in 1:trmsize[2,re]){
                    for(d in 1:(trmsize[1,re]-1)){
                      for(r in (d+1):trmsize[1,re]){
                        Ar[[re]][[c]][r,d] = lg_Ar[k];
                        k=k+1;
                      }}
                  }
                }else if(grepl("ustruc", cstruc[re])&cstruc[re]!="ustruc"){ # kronecker
                  for(d in 1:(trmsize[1,re]-1)){
                    for(r in (d+1):trmsize[1,re]){
                      Ar[[re]][[1]][r,d] = lg_Ar[k];
                      k=k+1;
                    }}
                  for(d in 1:(trmsize[2,re]-1)){
                    for(r in (d+1):trmsize[2,re]){
                      Ar[[re]][[2]][r,d] = lg_Ar[k];
                      k=k+1;
                    }}
                }
              }
            }
          }
          
          for(re in 1:ncol(trmsize)){
            if(cstruc[re] == "ustruc"){
              Ar[[re]] <- as.matrix(Matrix::bdiag(Ar[[re]]))
            }
            if(grepl("ustruc", cstruc[re])&cstruc[re]!="ustruc"){
              Ar[[re]] <- kronecker(Ar[[re]][[2]], Ar[[re]][[1]])
            }
            
            Ar[[re]] <- Ar[[re]]%*%t(Ar[[re]])
          }
          out$Ar <- Ar
        }
      }
      
      if((method %in% c("VA", "EVA")) && !is.null(randomX)){
        Abb <- param[names(param) == "Abb"]
        xdr <- ncol(xb)
        Ab <- param[names(param)=="Abb"]
        if(Ab.struct%in%c("blockdiagonal","diagonal")){
          Abs <- vector("list", p) #p*length(nsp)
          Ar.sds <- exp((Ab)[1:(p*xdr)])
          Ab <- Ab[-c(1:(p*xdr))]
          k=1;
          
          for(j in 1:p){
            Abs[[j]] <- diag(Ar.sds[1:xdr], ncol = ncol(xb))
            Ar.sds <- Ar.sds[-c(1:xdr)]
            if(Ab.struct == "blockdiagonal"){
              if(length(Ab)>0){
                for(d in 1:(xdr-1)){
                  for(r in (d+1):xdr){
                    Abs[[j]][r,d] = Ab[k];
                    k=k+1;
                  }}
              }
            }
            Abs[[j]] <- Abs[[j]]%*%t(Abs[[j]])
          }
        }else if(Ab.struct %in% c("MNdiagonal","MNunstructured")){
          Ab <- param[names(param)=="Abb"]
          Abs <- vector("list", 2)
          
          Ar.sds <- exp(Ab[1:(p+xdr-1)])
          Ab <- Ab[-c(1:(p+xdr-1))]
            
            Abs[[1]] <- diag(Ar.sds[1:xdr], xdr)
            Abs[[2]] <- diag(c(.3,Ar.sds[-c(1:xdr)]))
            if(Ab.struct == "MNunstructured" && ncol(xb)>1){
              # row covariance
              for(d in 1:(ncol(xb)-1)){
                for(r in (d+1):ncol(xb)){
                  Abs[[1]][r,d] = Ab[1];
                  Ab <- Ab[-1]
                }}
              }
              # column covariance
                sp = 0;
                for(cb in 1:length(blocks[-1])){
                    for (j in 1:Abranks[cb]){
                      for (r in (j+1):blocksp[cb]){
                        if(j<r && r<=blocksp[cb]){
                        Abs[[2]][r+sp,j+sp]=Ab[1];
                        Ab <- Ab[-1]
                        }
                      }
                  }
                  sp = sp +blocksp[cb]
                }

            Abs[[1]] <- Abs[[1]]%*%t(Abs[[1]])
            Abs[[2]] <- cov2cor(Abs[[2]]%*%t(Abs[[2]]))
        }else if(Ab.struct %in% c("diagonalCL1", "CL1")){
          Ar.sds <- exp(Ab[1:(sum(blocksp*ncol(xb))+p-length(blocksp))])
          Ab <- Ab[-c(1:(sum(blocksp*ncol(xb))+p-length(blocksp)))]
          SArmbs <- list()
          SArmC <- list()
          sp <- 1
          for(cb in 1:length(blocks[-1])){
            # build block diagonal matrices
            for(j in 1:blocksp[cb]){
              SArmbs[[sp]] <- diag(Ar.sds[1:ncol(xb)], ncol(xb))
              Ar.sds <- Ar.sds[-c(1:ncol(xb))]
              if(Ab.struct == "CL1" && ncol(xb)>1){
                for(d in 1:(ncol(xb)-1)){
                  for(r in (d+1):ncol(xb)){
                    SArmbs[[sp]][r,d] = Ab[1];
                    Ab <- Ab[-1]
                  }}
              }
              sp <- sp+1
            }
            # build second matrix, first diagonal entry fixed for identifiability
            SArmC[[cb]] = diag(c(1, if(blocksp[cb]>1)Ar.sds[1:(blocksp[cb]-1)]))
            Ar.sds <- Ar.sds[-c(1:(blocksp[cb]-1))]
            
            for (j in 1:Abranks[cb]){
              for (r in (j+1):blocksp[cb]){
                if(j<r && r<=blocksp[cb]){
                  SArmC[[cb]][r,j]=Ab[1];
                  Ab <- Ab[-1]
                }
              }
            }
            SArmC[[cb]] <- cov2cor(SArmC[[cb]]%*%t(SArmC[[cb]]))
          }
          Abs <- Matrix::bdiag(SArmbs)%*%kronecker(Matrix::bdiag(SArmC),diag(ncol(xb)))%*%Matrix::t(Matrix::bdiag(SArmbs))
        }else if(Ab.struct %in% c("CL2")){
          Ar.sds <- exp(Ab[1:(ncol(xb)-1+p*ncol(xb))])
          Ab <- Ab[-c(1:(ncol(xb)-1+p*ncol(xb)))]
          SArmR <- diag(c(1,Ar.sds[1:(ncol(xb)-1)]), ncol(xb))
          Ar.sds <- Ar.sds[-c(1:(ncol(xb)-1))]

            for(d in 1:(ncol(xb)-1)){
              for(r in (d+1):ncol(xb)){
                SArmR[r,d] = Ab[1];
                Ab <- Ab[-1]
              }}

          SArmPs <- vector("list", length(blocks)-1)
          for(cb in 1:length(blocks[-1])){
            SArmPs[[cb]] <- vector("list", ncol(xb))
            for(d in 1:ncol(xb)){
              if(blocksp[cb]>1){
              SArmPs[[cb]][[d]] <- diag(Ar.sds[1:blocksp[cb]], blocksp[cb])
              Ar.sds <- Ar.sds[-c(1:blocksp[cb])]
                for (j in 1:Abranks[cb]){
                  for (r in (j+1):blocksp[cb]){
                    if(j<r && r<=blocksp[cb]){
                      SArmPs[[cb]][[d]][r,j]=Ab[1];
                      Ab <- Ab[-1]
                    }
                  }
                }}else{
                  SArmPs[[cb]][[d]] <- diag(1,1)
                }
            }
          }
          # need to bind covariate-wise
          Abs <- vector("list", length=ncol(xb))
          for(d in 1:ncol(xb)){
            Abs[[d]] <- Matrix::bdiag(sapply(SArmPs, "[[", d,simplify=FALSE)) # get every dth element for each block
          }
          Abs <- Matrix::bdiag(Abs)%*%kronecker(cov2cor(SArmR%*%t(SArmR)),diag(p))%*%Matrix::t(Matrix::bdiag(Abs))
        }else if(Ab.struct == "diagonalCL2"){
          Abs <- vector("list", 1)
          for(d in 1:ncol(xb)){
            Ar.sds <- exp((Ab)[1:p])
            Ab <- Ab[-c(1:p)]
            Abs[[d]] <- diag(Ar.sds)
          }
          for(d in 1:ncol(xb)){
            
              sp = 0;
              for(cb in 1:length(blocks[-1])){
                  for (j in 1:Abranks[cb]){
                    for (r in (j+1):blocksp[cb]){
                      if(j<r && r<=blocksp[cb]){
                      Abs[[d]][r+sp,j+sp]=Ab[1];
                      Ab <- Ab[-1]
                    }
                  }
                }
                sp = sp +blocksp[cb]
              }
            
            Abs[[d]] <- Abs[[d]]%*%t(Abs[[d]])
          }
        }else if(Ab.struct == "unstructured"){
          Abs <- vector("list", 1)
          
          Ar.sds <- exp((Ab)[1:(p*ncol(xb))])
          Ab <- Ab[-c(1:(p*ncol(xb)))]

            for(cb in 1:length(blocks[-1])){
              Abs[[cb]] <- diag(Ar.sds[1:(blocksp[cb]*ncol(xb))])
              
              for(j in 1:Abranks[cb]){
                for(r in (j+1):(blocksp[cb]*ncol(xb))){
                  if(j<r && r<=(blocksp[cb]*ncol(xb))){
                  Abs[[cb]][r,j] = Ab[1];
                  Ab <- Ab[-1]
                  }
                }
            }
            Abs <- list(as.matrix(Matrix::bdiag(Abs)))
          }
          Abs[[1]] <- Abs[[1]]%*%t(Abs[[1]])
        }
        out$Ab <- Abs
      }
    }else{
      objrFinal <- list()
      optrFinal <- list()
    }
  
  if(is.null(formula1)){ out$formula <- formula} else {out$formula <- formula1}
  
  out$Xrandom <- xb
  out$D <- Xd
  out$TMBfn <- objrFinal
  out$TMBfn$par <- optrFinal$par #ensure params in this fn take final values
  out$convergence <- optrFinal$convergence == 0
  out$quadratic <- quadratic
  out$logL <- -out$logL
  out$zeta.struc <- zeta.struc
  out$beta0com <- beta0com


  return(out)
}
