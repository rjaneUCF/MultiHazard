#' Demonstrate the goodness of fit of the selected non-extreme marginal distribution
#'
#' Plots demonstrating the goodness of fit of a selected (not truncated) non-extreme marginal distribution to a dataset.
#'
#' @param Data Numeric vector containing realizations of the variable of interest.
#' @param Omit Character vector specifying any distributions that are not to be tested. Default \code{"NA"}, all distributions are fit.
#' @param x_lab Character vector of length one specifying. Label on the x-axis of histogram and cumulative distribution plot.
#' @param y_lim_min Numeric vector of length one specifying the lower y-axis limit of the histogram.
#' @param y_lim_max Numeric vector of length one specifying the upper y-axis limit of the histogram.
#' @param Selected Character vector of length one specifying the chosen distribution. Options are: asymmetric Laplace \code{"ALD"}, Gaussian \code{"Gaus"}, Gumbel \code{"Gum"}, Laplace \code{"Lapl"}, logistic \code{"Logis"}, and reverse Gumbel \code{"RGum"}.
#' @return Panel consisting of three plots. Upper plot: Plots depicting the AIC of the fitted distributions. Middle plot: Probability Density Functions (PDFs) of the \code{selected} distributions superimposed on a histogram of the data. Lower plot: Cumulative distribution function (CDFs) of the \code{selected} distribution overlaid on a plot of the empirical CDF.
#' @seealso \code{\link{Diag_Non_Con}}
#' @export
#' @examples
#' S20.Rainfall<-Con_Sampling_2D(Data_Detrend=S20.Detrend.df[,-c(1,4)],
#'                               Data_Declust=S20.Detrend.Declustered.df[,-c(1,4)],
#'                               Con_Variable="Rainfall",Thres=0.97)
#' Diag_Non_Con(Data=S20.Rainfall$Data$OsWL,x_lab="O-sWL (ft NGVD 29)",
#'              y_lim_min=0,y_lim_max=1.5)
#' Diag_Non_Con_Sel(Data=S20.Rainfall$Data$OsWL,x_lab="O-sWL (ft NGVD 29)",
#'                  y_lim_min=0,y_lim_max=1.5,Selected="Logis")
Diag_Non_Con_Sel<-function(Data, Omit=NA, x_lab = "Data",y_lim_min = 0,y_lim_max = 1,Selected){

  # Check if Data is provided
  if (missing(Data)) {
    stop("Data parameter is required")
  }

  # Check if Data is numeric
  if (!is.numeric(Data)) {
    stop("Data must be numeric, got: ", class(Data)[1])
  }

  # Check if Data is vector or can be converted to vector
  if (is.matrix(Data) || is.data.frame(Data)) {
    if (ncol(Data) > 1) {
      warning("Data has multiple columns. Using first column only.")
      Data <- Data[, 1]
    } else {
      Data <- as.vector(Data)
    }
  }

  # Check for empty data
  if (length(Data) == 0) {
    stop("Data is empty")
  }

  # Check for all NA values
  if (all(is.na(Data))) {
    stop("Data contains only NA values")
  }

  # Check minimum sample size
  if (length(na.omit(Data)) < 10) {
    stop("Data must have at least 10 non-missing observations, got: ", length(na.omit(Data)))
  }

  # Remove NA values and warn if any exist
  original_length <- length(Data)
  Data <- na.omit(Data)
  if (length(Data) < original_length) {
    warning("Removed ", original_length - length(Data), " NA values from Data")
  }

  # Check for infinite values
  if (any(is.infinite(Data))) {
    inf_count <- sum(is.infinite(Data))
    warning("Data contains ", inf_count, " infinite values. Removing them.")
    Data <- Data[is.finite(Data)]
  }

  # Check if we still have enough data after cleaning
  if (length(Data) < 10) {
    stop("After removing NA/infinite values, data has fewer than 10 observations: ", length(Data))
  }

  # Check for constant data
  if (length(unique(Data)) == 1) {
    stop("Data is constant (all values are the same). Cannot fit distributions.")
  }

  # Check for very low variance
  if (var(Data) < 1e-10) {
    warning("Data has very low variance (", var(Data), "). Distribution fitting may be unreliable.")
  }

  # Check Selected parameter is specified
  if (missing(Selected)) {
    stop("argument \"Selected\" is missing, with no default")
  }

  # Validate Omit parameter
  valid_distributions <- c("ALD","Gaus", "Gum", "Lapl", "Logis", "RGum")
  if (!is.na(Omit[1])) {
    if (!all(Omit %in% valid_distributions)) {
      invalid_omit <- Omit[!Omit %in% valid_distributions]
      stop("Invalid distribution names in Omit: ", paste(invalid_omit, collapse=", "),
           ". Valid options are: ", paste(valid_distributions, collapse=", "))
    }
    if (length(Omit) >= length(valid_distributions)) {
      stop("Cannot omit all distributions. At least one distribution must be tested.")
    }
  }

  # Validate Selected parameter
  if (length(Selected) != 1 || is.na(Selected) || !(Selected %in% valid_distributions)) {
    stop("Selected must be exactly one of: ", paste(valid_distributions, collapse=", "))
  }
  if (!is.na(Omit[1]) && Selected %in% Omit) {
    stop("Selected distribution '", Selected, "' is listed in Omit.")
  }

  if (y_lim_min >= y_lim_max) {
    stop("y_lim_min must be less than y_lim_max, got: y_lim_min = ", y_lim_min, ", y_lim_max = ", y_lim_max)
  }

  #Load Gamlss package
  if (!requireNamespace("gamlss.dist", quietly = TRUE)) {
    stop("The 'gamlss.dist' package is required but not installed.")
  }
  GU <- get("GU", envir = asNamespace("gamlss.dist"))
  RG <- get("RG", envir = asNamespace("gamlss.dist"))

  # Load density and cumulative functions safely
  dRG <- get("dRG", envir = asNamespace("gamlss.dist"))
  pRG <- get("pRG", envir = asNamespace("gamlss.dist"))
  dGU <- get("dGU", envir = asNamespace("gamlss.dist"))
  pGU <- get("pGU", envir = asNamespace("gamlss.dist"))

  #Distributions to test
  Dist<-c("ALD","Gaus","Gum","Lapl","Logis","RGum")
  Dist.2 <- Dist
  Test<-1:6
  if(is.na(Omit[1])==F){
    Test<-Test[-which(Dist %in% Omit)]
    Dist.2 <- Dist.2[-which(Dist %in% Omit)]
  }

  #Second omit vector for distributions where parameter estimation fails
  Omit.2 = rep(NA,3)

  par(mfrow=c(3,1))
  par(mar=c(4.2,4.2,1,1))

  #AIC result objects
  AIC.ALD <- NA
  AIC.Gaus <- NA
  AIC.Gum <- NA
  AIC.Lapl <- NA
  AIC.Logis <- NA
  AIC.RGum <- NA

  if(any(Test==3)){
    fit <- tryCatch(gamlss(Data  ~ 1, family=GU, trace=FALSE),
                    error = function(e) "error")
   if(fit[1] == "error") {
    Omit.2[1] = "Gum"
   } else {
    Omit.2[1] = ifelse(exp(fit$sigma.coefficients) < 0, "Gum", NA)
   }
  }

  if(any(Test==4)){
   fit <- tryCatch(fitdistr(Data, dlaplace, start=list(location=mean(Data),scale=sd(Data)/sqrt(2))),
                   error = function(e) "error")
   Omit.2[2] = ifelse(fit[1]=="error","Lapl",NA)
  }

  if(any(Test==6)){
   fit <- tryCatch(gamlss(Data ~ 1,family=RG, trace=FALSE),
                  error = function(e) "error")
   if(fit[1] == "error") {
    Omit.2[3] = "RGum"
   } else {
    Omit.2[3] = ifelse(exp(fit$sigma.coefficients) < 0, "RGum", NA)
   }
  }

  #Distributions to test
  if(any(!is.na(Omit.2))){
    Test<-Test[-which(Dist.2 %in% Omit.2[!is.na(Omit.2)])]
    if (Selected %in% Omit.2) stop("Fitting the selected distribution '", Selected, "' failed.")
  }


  #AIC
  if(any(Test==1)){
    fit<-fit_ald(Data)
    AIC.ALD<-fit$AIC
  }

  if(any(Test==2)){
    fit<-fitdistr(Data, "normal")
    AIC.Gaus<-2*length(fit$estimate)-2*fit$loglik
  }

  if(any(Test==3)){
    fit <- gamlss(Data  ~ 1, family= GU, trace =FALSE)
    AIC.Gum <-fit$aic
  }

  if(any(Test==4)){
    fit <- fitdistr(Data, dlaplace, start=list(location=mean(Data), scale=sd(Data)/sqrt(2)))
    AIC.Lapl<-2*length(coef(fit))-2*logLik(fit)
  }


  if(any(Test==5)){
    fit<-fitdistr(Data,"logistic")
    AIC.Logis<-2*length(fit$estimate)-2*fit$loglik
  }

  if(any(Test==6)){
    fit <- gamlss(Data ~ 1,family=RG, trace=FALSE)
    AIC.RGum<-fit$aic
  }

  mypalette<-brewer.pal(9,"Set1")
  plot(0,xlim=c(0,length(Test)),ylim=c(min(0,AIC.ALD,AIC.Gaus,AIC.Gum,AIC.Lapl,AIC.Logis,AIC.RGum,na.rm=T),max(0,AIC.ALD,AIC.Gaus,AIC.Gum,AIC.Lapl,AIC.Logis,AIC.RGum,na.rm=T)),type='n',xlab="Probability Distribution",ylab="AIC",xaxt='n',cex.axis=1,cex.lab=1,las=1)
  axis(1,seq(0.5,length(Test)-0.5,1),c("ALD","Gaussian","Gumbel","Laplace","Logistic","Rev. Gumbel")[Test],cex.axis=0.71)
  if(any(Test==1)){rect(which(Test==1)-0.5-length(Test)/40,0,which(Test==1)-0.5+length(Test)/40,AIC.ALD,col=ifelse(Selected=="ALD", mypalette[5], "white"))}
  if(any(Test==2)){rect(which(Test==2)-0.5-length(Test)/40,0,which(Test==2)-0.5+length(Test)/40,AIC.Gaus,col=ifelse(Selected=="Gaus", mypalette[3], "white"))}
  if(any(Test==3)){rect(which(Test==3)-0.5-length(Test)/40,0,which(Test==3)-0.5+length(Test)/40,AIC.Gum,col=ifelse(Selected=="Gum", mypalette[2], "white"))}
  if(any(Test==4)){rect(which(Test==4)-0.5-length(Test)/40,0,which(Test==4)-0.5+length(Test)/40,AIC.Lapl,col=ifelse(Selected=="Lapl", mypalette[4], "white"))}
  if(any(Test==5)){rect(which(Test==5)-0.5-length(Test)/40,0,which(Test==5)-0.5+length(Test)/40,AIC.Logis,col=ifelse(Selected=="Logis", mypalette[6], "white"))}
  if(any(Test==6)){rect(which(Test==6)-0.5-length(Test)/40,0,which(Test==6)-0.5+length(Test)/40,AIC.RGum,col=ifelse(Selected=="RGum", mypalette[1], "white"))}

  color = mypalette[c(5,3,2,4,6,1)][which(c("ALD","Gaus","Gum","Lapl","Logis","RGum") %in% Selected)]
  hist(Data, freq=FALSE,xlab=x_lab,ylim=c(y_lim_min,y_lim_max),col="white",main="",cex.lab=1,cex.axis=1,las=1)
  x<-seq(min(0,min(Data)),max(Data), length.out = 1000)

  legend("topright",paste("Fitted",Selected,"dist."),lty=1,col=color,cex=0.9,bty='n')
  #text(5.4,0.4,"(b)",font=2,cex=1.75)

  if(Selected=="ALD"){
    fit<-fit_ald(Data)
    lines(x,dald(x,fit$estimate[1],fit$estimate[2],fit$estimate[3]),col=mypalette[5],lwd=2)
  }

  if(Selected=="Gaus"){
    fit<-fitdistr(Data, "normal")
    lines(x,dnorm(x,fit$estimate[1],fit$estimate[2]),col=mypalette[3],lwd=2)
  }

  if(Selected=="Gum"){
    fit <- gamlss(Data  ~ 1, family=GU, trace=FALSE)
    lines(x,dGU(x,fit$mu.coefficients,exp(fit$sigma.coefficients)),col=mypalette[2],lwd=2)
  }

  if(Selected=="Lapl"){
    fit <- fitdistr(Data, dlaplace, start=list(location=mean(Data), scale=sd(Data)/sqrt(2)))
    lines(x,dlaplace(x,fit$estimate[1],fit$estimate[2]),col=mypalette[4],lwd=2)
  }

  if(Selected=="Logis"){
    fit<-fitdistr(Data,"logistic")
    lines(x,dlogis(x,fit$estimate[1],fit$estimate[2]),col=mypalette[6],lwd=2)
  }

  if(Selected=="RGum"){
    fit <- gamlss(Data ~ 1,family=RG, trace=FALSE)
    lines(x,dRG(x,fit$mu.coefficients,exp(fit$sigma.coefficients)),col=mypalette[1],lwd=2)
  }

  plot(sort(Data),seq(1,length(Data),1)/(length(Data)),xlim=c(min(Data),max(Data)),ylim=c(0,1),xlab=x_lab,ylab="P(X<x)",main="",pch=16,cex.lab=1,cex.axis=1,las=1)
  x<-seq(min(0, min(Data)), max(Data), length.out = 1000)
  eta<-sqrt((1/(2*length(Data)))*log(2/0.95))
  lines(sort(Data),ifelse(seq(1,length(Data),1)/(length(Data))+eta>1,1,seq(1,length(Data),1)/(length(Data))+eta),col=1,lty=2)
  lines(sort(Data),ifelse(seq(1,length(Data),1)/(length(Data))-eta<0,0,seq(1,length(Data),1)/(length(Data))-eta),col=1,lty=2)
  legend("bottomright",c("95% Conf. Interval",paste("Fitted",Selected, "dist.")),lty=c(2,1),col=c(1,color),cex=1,bty='n',border = "white")

  if(Selected=="ALD"){
    fit<-fit_ald(Data)
    lines(x,pald(x,fit$estimate[1],fit$estimate[2],fit$estimate[3]),col=mypalette[5],lwd=2)
  }

  if(Selected=="Gaus"){
    fit<-fitdistr(Data,"normal")
    lines(x,pnorm(x,fit$estimate[1],fit$estimate[2]),col=mypalette[3],lwd=2)
  }

  if(Selected=="Gum"){
    fit <- gamlss(Data  ~ 1, family=GU, trace=FALSE)
    lines(x,pGU(x,fit$mu.coefficients,exp(fit$sigma.coefficients)),col=mypalette[2],lwd=2)
  }

  if(Selected=="Lapl"){
    fit <- fitdistr(Data, dlaplace, start=list(location=mean(Data), scale=sd(Data)/sqrt(2)))
    lines(x,plaplace(x,fit$estimate[1],fit$estimate[2]),col=mypalette[4],lwd=2)
  }

  if(Selected=="Logis"){
    fit<-fitdistr(Data,"logistic")
    lines(x,plogis(x,fit$estimate[1],fit$estimate[2]),col=mypalette[6],lwd=2)
  }

  if(Selected=="RGum"){
    fit <- gamlss(Data ~ 1,family=RG, trace=FALSE)
    lines(x,pRG(x,fit$mu.coefficients,exp(fit$sigma.coefficients)),col=mypalette[1],lwd=2)
  }
}
