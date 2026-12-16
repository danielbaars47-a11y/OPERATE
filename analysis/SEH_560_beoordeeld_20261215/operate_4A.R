# OPERATE 4A v1.0 | research validation only | no training or file access
operate_4A <- function(data){
  inputs <- c("age_years","ruq_tenderness","bilirubin_umol_L","alt_U_L")
  stopifnot(is.data.frame(data),nrow(data)>0L,!anyDuplicated(names(data)),all(inputs %in% names(data)))
  v <- data[inputs]
  if(!all(vapply(v,function(x)is.numeric(x) && is.null(dim(x)),logical(1)))) stop("Use numeric columns and NA_real_ for missing values")
  age <- v[[1]]; ruq <- v[[2]]; bili <- v[[3]]; alt <- v[[4]]
  missing <- !complete.cases(v)
  bad <- function(x) is.infinite(x)|is.nan(x)
  invalid <- bad(age)|bad(ruq)|bad(bili)|bad(alt)|
    (!is.na(age)&(age<18))|(!is.na(ruq)&!ruq%in%0:1)|
    (!is.na(bili)&(bili<=0))|(!is.na(alt)&(alt<=0))
  ok <- !invalid & !missing
  lp <- rep(NA_real_,length(age))
  lp[ok] <- -7.22776876744247 + 0.320979229918659*(age[ok]/10) +
    1.94119191882895*ruq[ok] + 0.714146081276461*log2(bili[ok]) + 0.196486977659705*log2(alt[ok])
  p <- plogis(lp)
  data.frame(status=ifelse(invalid,"invalid",ifelse(missing,"missing","scored")),
             check_range=ok & (age>100|bili>1000|alt>10000),logit=lp,probability=p,at_least_5pct=p>=.05)
}
