# Run at project root with winIPCW >= 0.1.1 installed.
suppressPackageStartupMessages({library(winIPCW); library(survival)})
stopifnot(utils::packageVersion("winIPCW") >= "0.1.1")
data("windat", package="winIPCW")
fit_semi <- winIPCW(Surv(time,status) ~ Z1 + Z2 + Z3,
  data=windat,id="id",trt="A",endpoint="event_type",tau=17.86,
  method=c("ipcw","ctw"),priority=c(1,2),censor="cox",
  margin="semiparametric",copula="gumbel",sieve_df=5L)
summary(fit_semi)
dir.create("tutorial_output",showWarnings=FALSE)
write.csv(results(fit_semi),"tutorial_output/semiparametric_results.csv",row.names=FALSE)
write.csv(relative_standard_error(fit_semi),"tutorial_output/semiparametric_relative_se.csv",row.names=FALSE)
writeLines(capture.output(summary(fit_semi)),"tutorial_output/semiparametric_summary.txt")
