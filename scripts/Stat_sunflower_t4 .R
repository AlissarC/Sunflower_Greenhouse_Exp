#########################################
# packages necessary
R.version.string
#########################################
library(dplyr)
library(ggplot2)
library(car)
library(emmeans)
library(nlme)
library(piecewiseSEM)
library(multcomp)
library(r2glmm)
library(viridis)
library(MuMIn)
############## load data #################################################################### 
stat_all <- read.csv("../output/sunflower_clean.csv")
names(stat_all)
View(stat_all)

table(stat_all$time)

stat_t4 = subset(stat_all, time=="t4")
table(stat_t4$time)

stat_t4 <- stat_t4 %>%
  rename(Cumul_N = Cumulative_N_mg)

table(stat_t4$Cumul_N)

#############################  Analysis  #############################################

######################## Beta leaf ######################################################################################### 
hist(stat_t4$betaleaf)
hist(log(stat_t4$betaleaf))
nrow(stat_t4)
betaleaf_lm_t4 <- lm(log(betaleaf)~ Cumul_N*DSI,
                    data = stat_t4)
Anova(betaleaf_lm_t4) ## drought and N effects 

plot(betaleaf_lm_t4)
shapiro.test(residuals(betaleaf_lm_t4)) # 0.64
outlierTest(betaleaf_lm_t4)  ### No outliers
AIC(betaleaf_lm_t4) #14.99
vif(betaleaf_lm_t4) # no colinerarity
plot(resid(betaleaf_lm_t4) ~ fitted(betaleaf_lm_t4)) ## good
r.squaredGLMM(betaleaf_lm_t4) ## marginal : 0.27, conditional: 0.27
summary(betaleaf_lm_t4) 
qqline(residuals(betaleaf_lm_t4))
densityPlot(residuals(betaleaf_lm_t4))

residuals <- resid(betaleaf_lm_t4)
hist(residuals, breaks = 20, main = "Histogram of Residuals") ## not bad

################## N levels and colors ########################################

cumul_N_levels <- c(540, 1620)

# Actual  N levels
N_values <- c(525, 560, 1575, 1680)

# Color gradient
pal_N <- c("#a1d99b",   "#31a354",  "#8055A6",  "#40145F")

N_positions <- scales::rescale(N_values)

################## Prediction grid #############################################
DSI_range_t4 <- seq(
  min(stat_t4$DSI, na.rm = TRUE),
  max(stat_t4$DSI, na.rm = TRUE),
  length.out = 400)

newdat_t4<- expand.grid(
  DSI = DSI_range_t4,
  Cumul_N = cumul_N_levels)

################## Predictions ################################################
pred_log_betaleaf <- predict(
  betaleaf_lm_t4,
  newdata = newdat_t4,
  interval = "confidence")
newdat_t4$fit <- exp(pred_log_betaleaf[, "fit"])
newdat_t4$lwr <- exp(pred_log_betaleaf[, "lwr"])
newdat_t4$upr <- exp(pred_log_betaleaf[, "upr"])

################## Slope significance ##########################################

slopes_betaleaf <- emtrends(
  betaleaf_lm_t4, ~ Cumul_N, var = "DSI",
  at = list(Cumul_N = cumul_N_levels))

slopes_summary <- as.data.frame(
  summary(slopes_betaleaf, infer = c(TRUE, TRUE)))

print(slopes_summary)

# Select significant slopes
sig_N <- subset(slopes_summary, p.value < 0.05)$Cumul_N
pred_t4 <- subset(newdat_t4, Cumul_N %in% sig_N)

################## Figure: betaleaf ############################################
betaleaf_plot_t4 <- ggplot(stat_t4, aes(x = DSI)) +

  geom_ribbon(
    data = pred_t4,
    aes(ymin = lwr, ymax = upr, fill = Cumul_N, group = Cumul_N),
    alpha = 0.12,
    colour = NA,
    show.legend = FALSE) +
  
  geom_line(
    data = pred_t4,
    aes(y = fit, colour = Cumul_N, group = Cumul_N),
    linewidth = 2,
    linetype = "solid",
    show.legend = FALSE) +
  
  geom_point(
    aes(
      y = betaleaf,
      shape = factor(Drought_trt),
      fill = Cumul_N),
    colour = "grey20",
    stroke = 0.6,
    size = 3.5, alpha=0.8) +
  
  scale_shape_manual(
    values = c(24, 22, 21),
    name = "Drought Scenario") +
  
  scale_fill_gradientn(
    colours = scales::alpha(pal_N, 0.6),
    values = N_positions,
    limits = range(N_values),
    breaks = c(525, 1100, 1680),
    name = "N level",
    guide = guide_colourbar(
      barheight = grid::unit(4, "cm"),
      order = 1 )) +

  scale_colour_gradientn(
    colours = pal_N,
    values = N_positions,
    limits = range(N_values),
    guide = "none" ) +
  
  guides(
    shape = guide_legend(
      override.aes = list(fill = "white", size = 4),
      order = 2)) +
  
  coord_cartesian(xlim = range(DSI_range_t4)) +
  
  labs(
    x = expression(italic(DSI)),
    y = expression(italic(beta)["leaf"])) +
  
  theme_classic(base_size = 16) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 14, colour = "black"),
    axis.line    = element_line(linewidth = 0.8))

betaleaf_plot_t4

###############################################################################
######################## Ecost ############################################
hist(stat_t4$Ecost)
hist(log(stat_t4$Ecost))

Ecost_lm_t4 <- lm(log(Ecost)~ Cumul_N*DSI,
                               data = stat_t4)

Anova(Ecost_lm_t4) # Nothing

summary(Ecost_lm_t4)
shapiro.test(residuals(Ecost_lm_t4)) 
outlierTest(Ecost_lm_t4)  ### p = 0.11
AIC(Ecost_lm_t4) # 94.13
vif(Ecost_lm_t4) # no colinerarity
plot(resid(Ecost_lm_t4) ~ fitted(Ecost_lm_t4)) ## good
r.squaredGLMM(Ecost_lm_t4) ## marginal : 0.05, conditional: 0.05
summary(Ecost_lm_t4) 
qqnorm(residuals(Ecost_lm_t4))
qqline(residuals(Ecost_lm_t4))
densityPlot(residuals(Ecost_lm_t4))

residuals <- resid(Ecost_lm_t4)
hist(residuals, breaks = 20, main = "Histogram of Residuals") ## not bad

################## Predictions ################################################
pred_Ecost <- predict(
  Ecost_lm_t4,
  newdata = newdat_t4,
  interval = "confidence")
newdat_t4$fit <- exp(pred_Ecost[, "fit"])
newdat_t4$lwr <- exp(pred_Ecost[, "lwr"])
newdat_t4$upr <- exp(pred_Ecost[, "upr"])

################## Slope significance ##########################################

slopes_Ecost <- emtrends(
  Ecost_lm_t4, ~ Cumul_N, var = "DSI",
  at = list(Cumul_N = cumul_N_levels))

slopes_summary <- as.data.frame(
  summary(slopes_Ecost, infer = c(TRUE, TRUE)))

print(slopes_summary)

# Select significant slopes
sig_N <- subset(slopes_summary, p.value < 0.05)$Cumul_N
pred_t4 <- subset(newdat_t4, Cumul_N %in% sig_N)

################## Figure: Ecost ############################################
Ecost_plot_t4 <- ggplot(stat_t4, aes(x = DSI)) +
  
  geom_ribbon(
    data = pred_t4,
    aes(ymin = lwr, ymax = upr, fill = Cumul_N, group = Cumul_N),
    alpha = 0.12,
    colour = NA,
    show.legend = FALSE) +
  
  geom_line(
    data = pred_t4,
    aes(y = fit, colour = Cumul_N, group = Cumul_N),
    linewidth = 2,
    linetype = "solid",
    show.legend = FALSE) +
  
  geom_point(
    aes(
      y = Ecost,
      shape = factor(Drought_trt),
      fill = Cumul_N),
    colour = "grey20",
    stroke = 0.6,
    size = 3.5, alpha=0.8) +
  
  scale_shape_manual(
    values = c(24, 22, 21),
    name = "Drought Scenario") +
  
  scale_fill_gradientn(
    colours = scales::alpha(pal_N, 0.6),
    values = N_positions,
    limits = range(N_values),
    breaks = c(525, 1100, 1680),
    name = "N level",
    guide = guide_colourbar(
      barheight = grid::unit(4, "cm"),
      order = 1 )) +
  
  scale_colour_gradientn(
    colours = pal_N,
    values = N_positions,
    limits = range(N_values),
    guide = "none" ) +
  
  guides(
    shape = guide_legend(
      override.aes = list(fill = "white", size = 4),
      order = 2)) +
  
  coord_cartesian(xlim = range(DSI_range_t4)) +
  
  labs(
    x = expression(italic(DSI)),
    y = expression(plain(a)["plant"]~"(g roots g water"^{-1}*")")
  ) +
  
  theme_classic(base_size = 16) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 14, colour = "black"),
    axis.line    = element_line(linewidth = 0.8))

Ecost_plot_t4
###################################################################################
######################## Ncost ############################################
hist(stat_t4$Ncost)
hist(log(stat_t4$Ncost))

Ncost_lm_t4 <- lm(log(Ncost)~ Cumul_N*DSI,
                  data = stat_t4)

Anova(Ncost_lm_t4) # N effects and interactions

summary(Ncost_lm_t4)
shapiro.test(residuals(Ncost_lm_t4)) 
outlierTest(Ncost_lm_t4)  
AIC(Ncost_lm_t4) # 508.1741
vif(Ncost_lm_t4) # no colinerarity
plot(resid(Ncost_lm_t4) ~ fitted(Ncost_lm_t4)) ## good
r.squaredGLMM(Ncost_lm_t4) 
qqnorm(residuals(Ncost_lm_t4))
qqline(residuals(Ncost_lm_t4))
densityPlot(residuals(Ncost_lm_t4))

residuals <- resid(Ncost_lm_t4)
hist(residuals, breaks = 20, main = "Histogram of Residuals") ## not bad

################## Predictions ################################################
pred_Ncost <- predict(
  Ncost_lm_t4,
  newdata = newdat_t4,
  interval = "confidence")
newdat_t4$fit <- exp(pred_Ncost[, "fit"])
newdat_t4$lwr <- exp(pred_Ncost[, "lwr"])
newdat_t4$upr <- exp(pred_Ncost[, "upr"])

################## Slope significance ##########################################

slopes_Ncost <- emtrends(
  Ncost_lm_t4, ~ Cumul_N, var = "DSI",
  at = list(Cumul_N = cumul_N_levels))

slopes_summary <- as.data.frame(
  summary(slopes_Ncost, infer = c(TRUE, TRUE)))

print(slopes_summary)

# Select significant slopes
sig_N <- subset(slopes_summary, p.value < 0.05)$Cumul_N
pred_t4 <- subset(newdat_t4, Cumul_N %in% sig_N)

################## Figure: Ncost ############################################
Ncost_plot_t4 <- ggplot(stat_t4, aes(x = DSI)) +
  
  geom_ribbon(
    data = pred_t4,
    aes(ymin = lwr, ymax = upr, fill = Cumul_N, group = Cumul_N),
    alpha = 0.12,
    colour = NA,
    show.legend = FALSE) +
  
  geom_line(
    data = pred_t4,
    aes(y = fit, colour = Cumul_N, group = Cumul_N),
    linewidth = 2,
    linetype = "solid",
    show.legend = FALSE) +
  
  geom_point(
    aes(
      y = Ncost,
      shape = factor(Drought_trt),
      fill = Cumul_N),
    colour = "grey20",
    stroke = 0.6,
    size = 3.5, alpha=0.8) +
  
  scale_shape_manual(
    values = c(24, 22, 21),
    name = "Drought Scenario") +
  
  scale_fill_gradientn(
    colours = scales::alpha(pal_N, 0.6),
    values = N_positions,
    limits = range(N_values),
    breaks = c(525, 1100, 1680),
    name = "N level",
    guide = guide_colourbar(
      barheight = grid::unit(4, "cm"),
      order = 1 )) +
  
  scale_colour_gradientn(
    colours = pal_N,
    values = N_positions,
    limits = range(N_values),
    guide = "none" ) +
  
  guides(
    shape = guide_legend(
      override.aes = list(fill = "white", size = 4),
      order = 2)) +
  
  coord_cartesian(xlim = range(DSI_range_t4)) +
  
  labs(
    x = expression(italic(DSI)),
    y = expression(plain(b)["plant"]~"(g roots gN Leaves"^{-1}*")")
  ) +
  
  theme_classic(base_size = 16) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 14, colour = "black"),
    axis.line    = element_line(linewidth = 0.8))

Ncost_plot_t4

######################################################################################################################
############################## betaplant ####################################################
names(stat_t4)
hist(log(stat_t4$betaplant))
betaplant_lm_t4 <- lm(log(betaplant)~ Cumul_N*DSI,
                    data = stat_t4)
Anova(betaplant_lm_t4) # N effects and interaction. plus  drought effects 
summary(betaplant_lm_t4) 
shapiro.test(residuals(betaplant_lm_t4)) 
outlierTest(betaplant_lm_t4)  
AIC(betaplant_lm_t4) 
vif(betaplant_lm_t4) # no colinerarity
plot(resid(betaplant_lm_t4) ~ fitted(betaplant_lm_t4)) ## good
r.squaredGLMM(betaplant_lm_t4) 
summary(betaplant_lm_t4) 
qqnorm(residuals(betaplant_lm_t4))
qqline(residuals(betaplant_lm_t4))
densityPlot(residuals(betaplant_lm_t4))

residuals <- resid(betaplant_lm_t4)
hist(residuals, breaks = 20, main = "Histogram of Residuals") ## not bad
summary(betaplant_lm_t4)
range(stat_t4$betaplant)

################## Predictions ################################################
pred_betaplant <- predict(
  betaplant_lm_t4,
  newdata = newdat_t4,
  interval = "confidence")
newdat_t4$fit <- exp(pred_betaplant[, "fit"])
newdat_t4$lwr <- exp(pred_betaplant[, "lwr"])
newdat_t4$upr <- exp(pred_betaplant[, "upr"])

################## Slope significance ##########################################

slopes_betaplant <- emtrends(
  betaplant_lm_t4, ~ Cumul_N, var = "DSI",
  at = list(Cumul_N = cumul_N_levels))

slopes_summary <- as.data.frame(
  summary(slopes_betaplant, infer = c(TRUE, TRUE)))

print(slopes_summary)

# Select significant slopes
sig_N <- subset(slopes_summary, p.value < 0.05)$Cumul_N
pred_t4 <- subset(newdat_t4, Cumul_N %in% sig_N)

################## Figure: betaplant ############################################
betaplant_plot_t4 <- ggplot(stat_t4, aes(x = DSI)) +
  
  geom_ribbon(
    data = pred_t4,
    aes(ymin = lwr, ymax = upr, fill = Cumul_N, group = Cumul_N),
    alpha = 0.12,
    colour = NA,
    show.legend = FALSE) +
  
  geom_line(
    data = pred_t4,
    aes(y = fit, colour = Cumul_N, group = Cumul_N),
    linewidth = 2,
    linetype = "solid",
    show.legend = FALSE) +
  
  geom_point(
    aes(
      y = betaplant,
      shape = factor(Drought_trt),
      fill = Cumul_N),
    colour = "grey20",
    stroke = 0.6,
    size = 3.5, alpha=0.8) +
  
  scale_shape_manual(
    values = c(24, 22, 21),
    name = "Drought Scenario") +
  
  scale_fill_gradientn(
    colours = scales::alpha(pal_N, 0.6),
    values = N_positions,
    limits = range(N_values),
    breaks = c(525, 1100, 1680),
    name = "N level",
    guide = guide_colourbar(
      barheight = grid::unit(4, "cm"),
      order = 1 )) +
  
  scale_colour_gradientn(
    colours = pal_N,
    values = N_positions,
    limits = range(N_values),
    guide = "none" ) +
  
  guides(
    shape = guide_legend(
      override.aes = list(fill = "white", size = 4),
      order = 2)) +
  
  coord_cartesian(xlim = range(DSI_range_t4)) +
  
  labs(
    x = expression(italic(DSI)),
    y = expression(italic(beta)["plant"] ~ (g~water~g~N~leaves^{-1})))+ 
  
  theme_classic(base_size = 16) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 14, colour = "black"),
    axis.line    = element_line(linewidth = 0.8))

betaplant_plot_t4


####################### Structural equation model ################################
plot(stat_t4$betaleaf, stat_t4$vcmax_tleaf)

sunflower_beta <- psem(
  lm1 <- lm(Ncost~ DSI + Cumul_N , data = stat_t4),
  lm2 <- lm(Ecost ~DSI, data = stat_t4),
  lm3 <- lm(betaplant~Ncost + Ecost, data = stat_t4),
  lm4 <- lm(betaleaf~ betaplant+ DSI + Cumul_N , data = stat_t4),
  lm5 <- lm(vcmax_tleaf~betaleaf + betaplant, data = stat_t4),
  lm6 <- lm(Narea~vcmax_tleaf, data = stat_t4))

summary(sunflower_beta)
plot(sunflower_beta)

