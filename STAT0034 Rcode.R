library(tidyverse)
library(zoo)
library(sandwich)
library(lmtest)
library(purrr)
library(ggplot2)
library(scales)
library(tseries)
library(boot)

# read data
gdp_raw <- read_csv("~/Desktop/GDP.csv")
gdp_raw <- rename(gdp_raw, obs_date = observation_date, GDP = GDP)

gdpdef_raw <- read_csv("~/Desktop/GDPDEF.csv")
gdpdef_raw <- rename(gdpdef_raw, obs_date = observation_date, GDPDEF = GDPDEF)

m1_raw <- read_csv("~/Desktop/M1SL.csv")
m1_raw <- rename(m1_raw, obs_date = observation_date, M1SL = M1SL)

tbill_raw <- read_csv("~/Desktop/TB3MS.csv")
tbill_raw <- rename(tbill_raw, obs_date = observation_date, TB3MS = TB3MS)

# transfer monthly to quarterly
quarterly <- function(df, var) {
  val <- aggregate(df[[var]],list(quarter = as.yearqtr(as.Date(df$obs_date))),
                   mean, na.rm = TRUE)
  names(val) <- c("quarter", var)
  val
}
m1_q <- quarterly(m1_raw, "M1SL")
tb_q <- quarterly(tbill_raw, "TB3MS")
gdp_q <- data.frame(quarter = as.yearqtr(as.Date(gdp_raw$obs_date)),
                    GDP = as.numeric(gdp_raw$GDP))
gdpdef_q <- data.frame(quarter = as.yearqtr(as.Date(gdpdef_raw$obs_date)),
                       GDPDEF  = as.numeric(gdpdef_raw$GDPDEF))

# merge all the data
df1 <- merge(gdp_q, gdpdef_q, by = "quarter", all = TRUE)
df1 <- merge(df1, m1_q,by = "quarter", all = TRUE)
df1 <- merge(df1,tb_q,by = "quarter", all = TRUE)
df1 <- df1[order(df1$quarter), ]

# deal with missing values
df1 <- df1[!is.na(df1$GDP)& !is.na(df1$GDPDEF) & !is.na(df1$M1SL) 
           & !is.na(df1$TB3MS), ]

# data construction
df1$price_index <- df1$GDPDEF / 100
df1$real_gdp <- df1$GDP / df1$price_index
df1$real_m1 <- df1$M1SL/ df1$price_index
df1$m_ratio <- df1$real_m1/ df1$real_gdp
df1$i <- df1$TB3MS/100
df1$ln_mratio <- log(df1$m_ratio)
df1$ln_i<- log(df1$i)

# filter positive i
df1 <- df1[df1$i > 0, ]

# drop na lni
df1 <- df1[!is.na(df1$ln_mratio) & !is.na(df1$ln_i), ]

# summary info
sample_info <- data.frame(start = min(df1$quarter),end = max(df1$quarter),
                          N = nrow(df1))
print(sample_info)

# estimate money demand
## Log–log:
model_loglog <- lm(ln_mratio ~ ln_i, data = df1) #ln(m) = ln(A) - eta*ln(i)
eta_loglog   <- -coef(model_loglog)[["ln_i"]] #eta = -coef(ln_i)
A_loglog     <- exp(coef(model_loglog)[["(Intercept)"]]) #A = exp(intercept)
r2_loglog    <- summary(model_loglog)$r.squared

## Semi-log:
model_semi <- lm(ln_mratio ~ i, data = df1) # ln(m) = ln(B) - eps*i
eps_hat    <- -coef(model_semi)[["i"]] #eps = -coef(i)
B_semi     <- exp(coef(model_semi)[["(Intercept)"]]) #B = exp(intercept)
r2_semi    <- summary(model_semi)$r.squared

## HAC/Newey-West loglog
nw_ll <- coeftest(model_loglog, vcov = NeweyWest(model_loglog, lag = 4, 
                                                 prewhite = FALSE))
## HAC/Newey-West semilog
nw_sl <- coeftest(model_semi, vcov = NeweyWest(model_semi, 
                                               lag = 4, prewhite = FALSE))
print(coeftest(model_loglog))
print(coeftest(model_semi))
print("Newey-West (HAC) robust t-stats:")
print(nw_ll)
print(nw_sl)

#summary statistics:
summary(df1[, c("m_ratio", "ln_mratio", "i", "ln_i", "real_gdp", "real_m1")])

#time series plot:
df1$quarter_date <- as.Date(df1$quarter)

# tsp lni
ggplot(df1, aes(x = quarter_date, y = ln_i)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot of ln(i)",
       x = "Quarter", y = "percent") +
  theme_minimal()

# tsp ln mratio
ggplot(df1, aes(x = quarter_date, y = ln_mratio)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot of ln(mratio)",
       x = "Quarter", y = "ln(M1/GDP)") +
  theme_minimal()

# tsp real_m1
ggplot(df1, aes(x = quarter_date, y = real_m1)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot of real M1",
       x = "Quarter", y = "Real M1") +
  theme_minimal()

# tsp real GDP
ggplot(df1, aes(x = quarter_date, y = real_gdp)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot of real gdp",
       x = "Quarter", y = "Real GDP") +
  theme_minimal()

# tsp for the i
ggplot(df1, aes(x = quarter_date, y = i * 100)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot for the treasure bill",
       x = "Quarter", y = "Interest Rate (%)") +
  theme_minimal()

# tsp for money-to-income ratio
ggplot(df1, aes(x = quarter_date, y = m_ratio)) +
  geom_line(color = "blue") +
  labs(title = "Time series plot for the Money-income ratio",
       x = "Quarter", y = "M1 / GDP") +
  theme_minimal()

# Scatter plot
ggplot(df1, aes(x = ln_i, y = ln_mratio)) +
  geom_point(alpha = 0.4, color = "blue", size = 1) +
  geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.9) +          
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "blue",
              linewidth = 0.9, span = 0.6) +                                         
  labs(title = "Scatter: ln(mratio) vs ln(i)",
       x = "ln(i)", y = "ln(mratio)") +
  theme_minimal()

ggplot(df1, aes(x = i, y = ln_mratio)) +
  geom_point(alpha = 0.4, color = "blue", size = 1) +
  geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.9) +         
  geom_smooth(method = "loess", se = FALSE, linetype = "dashed", color = "blue",
              linewidth = 0.9, span = 0.6) +                                       
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +                
  labs(title = "Scatter: ln(mratio) vs i",
       x = "Interest rate (%)", y = "ln(mratio)") +
  theme_minimal()

# ADF test on ln(m_t)
adf_ln_m <- adf.test(df1$ln_mratio)

# ADF test on ln(i_t)
adf_ln_i <- adf.test(df1$ln_i)
# ADF test on i_t
adf_i <- adf.test(df1$i)
print(adf_ln_m)
print(adf_ln_i)
print(adf_i)

# Pearson test
cor(df1[, c("ln_mratio", "ln_i")], use = "complete.obs")
cor(df1[, c("ln_mratio", "i")], use = "complete.obs")

# R-square output
cat("R^2 (log–log): ", r2_loglog, "\n")
cat("R^2 (semi-log):", r2_semi,  "\n")

# Coefficients
coef(model_loglog)[["ln_i"]]
coef(model_semi)[["i"]]
# welfare mapping (loglog)
welfare_loglog <- function(i, A, eta) (eta/(1-eta)) * A * i^(1-eta)
# Semi-log
welfare_semi <- function(i, B, eps) (B/eps) * (1 - (1 + eps*i) * exp(-eps*i))
# Point estimates at selected rates
rates <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10)
out <- tibble(
  rate_pct = rates*100,
  w_loglog_pct = welfare_loglog(rates, A_loglog, eta_loglog)*100,
  w_semilog_pct= welfare_semi(rates, B_semi,  eps_hat)*100
)
print(out)

# plot of i vs. w
imat <- seq(0, 0.15, length.out = 1200)  
df <- tibble(
  i = rep(imat, 2), W = c(welfare_loglog(imat,A_loglog,eta_loglog),
        welfare_semi(imat,B_semi,eps_hat)),
  spec = factor(rep(c("Log–log", "Semi-log"), each = length(imat)))
)
ggplot(df, aes(x = i, y = W, color = spec)) +
  geom_line(size = 0.8) +
  scale_color_manual(values = c("Log–log" = "red", "Semi-log" = "blue")) +
  labs(x = "i", y = "w", color = NULL) +
  theme_minimal()

# bootstrap
set.seed(24088241)
welf_stat <- function(data, indices, r1 = 0.03, r2 = 0.10)
{
  d <- data[indices, , drop = FALSE]
  fit_ll <- lm(ln_mratio ~ ln_i, data = d)
  A   <- exp(coef(fit_ll)[1]);  eta <- -coef(fit_ll)[2]
  fit_sl <- lm(ln_mratio ~ i, data = d)
  B   <- exp(coef(fit_sl)[1]);  eps <- -coef(fit_sl)[2]
  
  return(c(
    loglog_r1  = welfare_loglog(r1,A,eta)*100,
    loglog_r2  = welfare_loglog(r2,A,eta)*100,
    semilog_r1 = welfare_semi(r1,B,eps)*100,
    semilog_r2 = welfare_semi(r2,B,eps)*100
  ))
}

# run bootstrap with 1000 
results <- boot(data = df1, statistic = welf_stat, R = 1000, r1 = 0.03, r2 = 0.10)

# get 95% confidence intervals
ci_ll_3  <- boot.ci(results, type = "perc", index = 1)  # Log–log at 3%
ci_ll_10 <- boot.ci(results, type = "perc", index = 2)  # Log–log at 10%
ci_sl_3  <- boot.ci(results, type = "perc", index = 3)  # semi-log at 3%
ci_sl_10 <- boot.ci(results, type = "perc", index = 4)  # semi-log at 10%
print(ci_ll_3)
print(ci_ll_10)
print(ci_sl_3)
print(ci_sl_10)
boot_mat <- results$t # put into the matrix
colnames(boot_mat) <- names(results$t0)  # check the name of col 

df_plot <- data.frame(
  wc = c(boot_mat[, "loglog_r1.ln_i"], boot_mat[, "loglog_r2.ln_i"],
         boot_mat[, "semilog_r1.(Intercept)"], 
         boot_mat[, "semilog_r2.(Intercept)"]),
  model = rep(c("log", "log", "semi", "semi"), each=nrow(boot_mat)),
  rate  = factor(rep(c("3%", "10%", "3%", "10%"), eac =nrow(boot_mat)),
                 levels = c("3%", "10%"))
)
# get the mean
means_df <- aggregate(wc ~ model + rate, data = df_plot, FUN = mean)
names(means_df)[3] <- "mu"
#plot the distribution
ggplot(df_plot, aes(x = wc)) +
  geom_histogram(bins = 30, fill = "grey50", alpha = 0.7) +
  geom_vline(data = means_df, aes(xintercept = mu), color = "red", 
             linewidth = 0.9) +
  facet_grid(model ~ rate, scales = "free") +
  labs(x = "Welfare cost", y = "Frequency") +
  theme_minimal()

# money demand curve
i_min  <- max(0, min(df1$i, na.rm = TRUE))
i_max  <- max(df1$i, na.rm = TRUE)
i_ma <- seq(i_min, i_max, length.out = 800)

B_semi <- A_semi
curves <- tibble(i = rep(i_ma, 2), 
                 m = c(A_loglog * i_ma^(-eta_loglog), # log–log
                   B_semi* exp(-eps_hat * i_ma)),    # semi-log
  model = factor(rep(c("log–log","semi-log"), each = length(i_ma)))
)

ggplot() +
  geom_point(data = df1, aes(x = i, y = m_ratio), shape = 21, fill = "white", 
             color = "black", size = 1) +
  geom_line(data = curves, aes(x = i, y = m, linetype = model), 
            linewidth = 1) +
  scale_linetype_manual(values = c("solid","dashed")) +
  labs(x = "i", y = "mratio", linetype = NULL) +
  theme_minimal()






