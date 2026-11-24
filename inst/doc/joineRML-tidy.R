## ----load-joineRML, include=FALSE---------------------------------------------
library(RcppArmadillo)
RcppArmadillo::armadillo_throttle_cores(2)

Sys.setenv(OMP_THREAD_LIMIT = 1)
Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)
Sys.setenv(ARMA_OPENMP_THREADS = 1)
Sys.setenv(R_INSTALL_NCPUS = 1)
options(Ncpus = 1)

library(joineRML)
library(knitr)

## ----hvd_data-----------------------------------------------------------------
data(heart.valve)
hvd <- heart.valve[!is.na(heart.valve$grad) & !is.na(heart.valve$lvmi), ]

## ----hvd_data_small-----------------------------------------------------------
hvd <- hvd[hvd$num <= 50, ]

## ----hvd_model_fit------------------------------------------------------------
fit <- mjoint(
  formLongFixed = list(
    "grad" = log.grad ~ time + sex + hs,
    "lvmi" = log.lvmi ~ time + sex
  ),
  formLongRandom = list(
    "grad" = ~ 1 | num,
    "lvmi" = ~ time | num
  ),
  formSurv = Surv(fuyrs, status) ~ age,
  data = list(hvd, hvd),
  timeVar = "time",
  seed = 12345
)

## ----tidy---------------------------------------------------------------------
tidy(fit)

## ----tidy-long----------------------------------------------------------------
tidy(fit, component = "longitudinal")

## ----tidy-all-----------------------------------------------------------------
tidy(fit, component = "all", conf.int = TRUE)

## ----tidy-ci------------------------------------------------------------------
tidy(fit, conf.int = TRUE)
tidy(fit, conf.int = TRUE, conf.level = 0.99)

## ----tidy-hazard-ratios-------------------------------------------------------
tidy(fit, conf.int = TRUE, exponentiate = TRUE)

## ----tidy-plotting, fig.height=5, fig.width=5, fig.align="center"-------------
library(ggplot2)
out <- tidy(fit, conf.int = TRUE)
ggplot(out, aes(x = term, y = estimate, ymin = conf.low, ymax = conf.high)) +
  geom_point() +
  geom_errorbar()

## ----augment-nd-grad----------------------------------------------------------
preds <- augment(fit)
head(preds[, c("num", "log.grad", ".fitted_grad_0", ".fitted_grad_1", ".resid_grad_0", ".resid_grad_1")])

## ----augment-nd-lvmi----------------------------------------------------------
head(preds[, c("num", "log.lvmi", ".fitted_lvmi_0", ".fitted_lvmi_1", ".resid_lvmi_0", ".resid_lvmi_1")])

## ----augment-plot-------------------------------------------------------------
out <- preds[preds$num %in% c(26, 36, 227, 244), ]
ggplot(out, aes(x = time, colour = num)) +
  geom_line(aes(y = log.grad, linetype = "Measured")) +
  geom_line(aes(y = .fitted_grad_1, linetype = "Fitted")) +
  labs(linetype = "Type", colour = "ID", y = "Aortic gradient")

## ----glance-fit---------------------------------------------------------------
glance(fit)

## ----residual-scales----------------------------------------------------------
sigma(fit)                  # Residual standard deviations, named by outcome
coef(fit)$sigma2             # Residual variances

## ----glance-fit2--------------------------------------------------------------
fit2 <- mjoint(
  formLongFixed = list(
    "grad" = log.grad ~ time + sex + hs,
    "lvmi" = log.lvmi ~ time + sex
  ),
  formLongRandom = list(
    "grad" = ~ 1 | num,
    "lvmi" = ~ 1 | num
  ),
  formSurv = Surv(fuyrs, status) ~ age,
  data = list(hvd, hvd),
  timeVar = "time",
  seed = 67890
)

## ----glance-comparison--------------------------------------------------------
glance(fit)
glance(fit2)

## ----glance-comparison-table--------------------------------------------------
anova(fit2, fit, test = FALSE)

## ----model-extraction---------------------------------------------------------
nobs(fit)
terms(fit, process = "Longitudinal", k = 2)
head(model.frame(fit, process = "Longitudinal", k = 2))
head(model.matrix(fit, process = "Longitudinal", k = 2))
coef(fit, process = "Longitudinal", k = 2)
vcov(fit, process = "Longitudinal", k = 2)

## ----event-extraction---------------------------------------------------------
head(model.matrix(fit, process = "Event"))
coef(fit, process = "Event")
vcov(fit, process = "Event")

## ----modelsummary-table, eval=requireNamespace("modelsummary", quietly=TRUE)----
table_model <- structure(
  list(tidy = tidy(fit, conf.int = TRUE), glance = glance(fit)),
  class = "modelsummary_list"
)
modelsummary::modelsummary(
  list("Joint model" = table_model),
  gof_map = data.frame(
    raw = c("nobs", "nevent", "AIC", "BIC"),
    clean = c("Subjects", "Events", "AIC", "BIC"),
    fmt = c(0, 0, 1, 1)
  ),
  output = "markdown"
)

## ----gtsummary-table, eval=requireNamespace("gtsummary", quietly=TRUE)--------
table_data <- tidy(fit, component = "all", conf.int = TRUE)
table_data <- table_data[c("component", "outcome", "term", "estimate",
                           "conf.low", "conf.high", "p.value")]
gtsummary::as_gtsummary(table_data) |>
  gtsummary::modify_header(
    component = "Component", outcome = "Outcome", term = "Term",
    estimate = "Estimate", conf.low = "Lower 95% CI",
    conf.high = "Upper 95% CI", p.value = "p-value"
  ) |>
  gtsummary::modify_fmt_fun(
    c(estimate, conf.low, conf.high) ~ gtsummary::label_style_number(digits = 3),
    p.value ~ gtsummary::label_style_pvalue(digits = 3)
  )

## ----echo=FALSE, message=FALSE------------------------------------------------
RcppArmadillo::armadillo_reset_cores()

