# Research reproduction only. Not validated for patient care or for ruling out another diagnosis.
# Use the coefficients.csv supplied with this release. No training or data access on source().
operate_probability <- function(data, model, sample, file="coefficients.csv") {
  stopifnot(is.data.frame(data),nrow(data)>0L,!anyDuplicated(names(data)),
            length(model)==1L,model %in% c("4A","4C","5A"),
            length(sample)==1L,sample %in% c("common","available"),
            sample=="common" || model=="4A")
  vars <- c(age10="age_years", tender="ruq_tenderness", pain="ruq_pain",
            log2_bili="bilirubin_umol_L",log2_alt="alt_U_L")
  if(model=="4A") vars <- vars[names(vars)!="pain"]
  if(model=="4C") vars <- vars[names(vars)!="age10"]
  stopifnot(all(vars %in% names(data)))
  z <- read.csv(file,stringsAsFactors=FALSE)
  z <- z[z$model==model & z$sample==sample,,drop=FALSE]
  stopifnot(identical(z$term,c("intercept",names(vars))),all(is.finite(z$beta)))
  X <- matrix(1,nrow(data),nrow(z))
  for (j in seq_along(vars)) {
    v <- data[[vars[j]]]
    stopifnot(is.numeric(v),all(is.finite(v)|is.na(v)))
    if(names(vars)[j] %in% c("pain","tender")) stopifnot(all(is.na(v)|v %in% 0:1))
    else stopifnot(all(is.na(v)|v>0))
    if(names(vars)[j]=="age10") v <- v/10
    if(startsWith(names(vars)[j],"log2_")) v <- log2(v)
    X[,j+1L] <- v
  }
  as.numeric(plogis(X %*% z$beta))
}
