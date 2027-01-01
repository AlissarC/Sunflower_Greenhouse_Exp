library(magick)
library(gridExtra)
library(grid)
library(ggplot2)
library(viridis)
library(cowplot)
library(patchwork)
library(dplyr)
library(ggpubr)
#################################### Hypotheses figure ########################################
 ###### Fig 1a
drought <- seq(0, 1, length.out = 200)

# Conceptual responses
data <- data.frame(
  Drought = rep(drought, 2),
  beta_leaf = c(
    560 - 350 * drought,   # HN: steeper decline
    680 - 150 * drought    # LN: moderated decline
  ),
  N_level = rep(c("HN", "LN"), each = 200)
)

# Custom colors
col_N <- c(
  "HN" = "#440154",  # dark blue
  "LN" = "#527A1B"   # viridis-like green
)

# Plot
Fig1a_H <- ggplot(data, aes(x = Drought, y = beta_leaf, 
                 color = N_level, linetype = N_level)) +
  
  geom_line(linewidth = 1.8) +
  
  scale_color_manual(values = col_N,
                     labels = c("HN", "LN")) +
  
  scale_linetype_manual(values = c("HN" = "solid",
                                   "LN" = "solid")) +
  
  labs(
    x = "Drought severity ",
    y = expression(beta[leaf] ~ "and" ~ beta[plant])
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.title = element_blank(),  # removes legend title
    axis.title = element_text(face = "bold")
  )
Fig1a_H

############## Import Fig 1b
#trim
Fig1b_img <- image_read("../Fig/Fig1b.png")
Fig1b_img_trim <- image_trim(Fig1b_img)
image_write(Fig1b_img_trim, "biorender_trim.png", format = "png")

#Right panel
b_panel <- ggdraw() +
  draw_image("biorender_trim.png",x = 0, y = 0, width = 1, height = 1)

#Combine
Figure1 <- plot_grid(
  Fig1a_H,
  b_panel,
  nrow = 1,
  rel_widths = c(1, 1)
)
Figure1

ggsave("../Fig/Fig1.png",Figure1,width = 14,height = 7,units = "in")
ggsave("../Fig/Fig1.tiff",Figure1,width = 14,height = 6,units = "in", dpi = 600, compression="lzw")

ggsave(filename = "../Fig/Fig1.pdf",plot = Figure1,device = cairo_pdf,width = 8,
       height = 6,units = "in",bg = "white")
############################## Fig 2##################################################

Fig_2_data <- read.csv('../input/transpiration_all.csv')
names(Fig_2_data)
Fig_2_data$plant_id <- paste0("p", Fig_2_data$plant_id)
Fig_2_data$plant_id = as.character(Fig_2_data$plant_id)

LNSPD= subset(Fig_2_data, n_trt=="LN"&Drought_trt=="SPD")
HNSPD= subset(Fig_2_data, n_trt=="HN"&Drought_trt=="SPD")
HNFDD= subset(Fig_2_data, n_trt=="HN"&Drought_trt=="FDD")
LNFDD= subset(Fig_2_data, n_trt=="LN"&Drought_trt=="FDD")

Fig2a <- ggplot(data = HNSPD, aes(x = DAD, y = SWC.FC, color = plant_id)) +
  geom_point(size = 3, alpha=0.5) +   # Add points with shapes for nitrogen levels
  geom_line(aes(group = plant_id), size = 1)+
  theme(legend.position = "right",
        plot.title = element_text(size = rel(5), hjust = 1, vjust = 1),  
        plot.title.position = "panel",  
        legend.title = element_text(size = rel(2.2)),
        legend.text = element_text(size = rel(2.2)),
        plot.tag = element_text(size = rel(4)),
        axis.title.y=element_text(size=rel(4), colour = 'black'),
        axis.title.x=element_text(size=rel(4), colour = 'black'),
        axis.text.x=element_text(size=rel(4), colour = 'black'),
        axis.text.y=element_text(size=rel(4), colour = 'black'),
        panel.background = element_rect(fill = 'white', colour = 'black'),
        panel.grid.major = element_line(colour = "grey"),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)) +
  #ylab(expression(italic('FC')[''] *' (g water g soil' ^ '-1' * ')')) +
  ylab(expression(italic('SWC')['FC,t']))+
  xlab(expression (italic('DAD')))+
  labs(title = "HN-SPD")  
Fig2a


Fig2b <- ggplot(data = LNSPD, aes(x = DAD, y = SWC.FC, color = plant_id)) +
  geom_point(size = 3, alpha = 0.5) +   # Add points with shapes for nitrogen levels
  geom_line(aes(group = plant_id), size = 1)+
  theme(legend.position = "right",
        plot.title = element_text(size = rel(5), hjust = 1, vjust = 1),  
        plot.title.position = "panel",  
        legend.title = element_text(size = rel(2.2)),
        legend.text = element_text(size = rel(2.2)),
        plot.tag = element_text(size = rel(4)),
        axis.title.y=element_text(size=rel(4), colour = 'black'),
        axis.title.x=element_text(size=rel(4), colour = 'black'),
        axis.text.x=element_text(size=rel(4), colour = 'black'),
        axis.text.y=element_text(size=rel(4), colour = 'black'),
        panel.background = element_rect(fill = 'white', colour = 'black'),
        panel.grid.major = element_line(colour = "gray"),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)) +
  #ylab(expression(italic('FC')[''] *' (g water g soil' ^ '-1' * ')')) +
  ylab(expression(italic('SWC')['FC,t']))+
  xlab(expression (italic('DAD')))+
  labs(title = "LN-SPD")  # Add title here
Fig2b


Fig2c <- ggplot(data = HNFDD, aes(x = DAD, y = SWC.FC, color = plant_id)) +
  geom_point(size = 3, alpha=0.5) +   # Add points with shapes for nitrogen levels
  geom_line(aes(group = plant_id), size = 1)+
  theme(legend.position = "right",
        plot.title = element_text(size = rel(5), hjust = 1, vjust = 1),  
        plot.title.position = "panel",  
        legend.title = element_text(size = rel(2.2)),
        legend.text = element_text(size = rel(2.2)),
        plot.tag = element_text(size = rel(4)),
        axis.title.y=element_text(size=rel(4), colour = 'black'),
        axis.title.x=element_text(size=rel(4), colour = 'black'),
        axis.text.x=element_text(size=rel(4), colour = 'black'),
        axis.text.y=element_text(size=rel(4), colour = 'black'),
        panel.background = element_rect(fill = 'white', colour = 'black'),
        panel.grid.major = element_line(colour = "grey"),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)) +
  #ylab(expression(italic('FC')[''] *' (g water g soil' ^ '-1' * ')')) +
  ylab(expression(italic('SWC')['FC,t']))+
  xlab(expression (italic('DAD')))+
  labs(title = "HN-FDD")  # Add title here
Fig2c


Fig2d <- ggplot(data = LNFDD, aes(x = DAD, y = SWC.FC, color = plant_id)) +
  geom_point(size = 3, alpha = 0.5) +   # Add points with shapes for nitrogen levels
  geom_line(aes(group = plant_id), size = 1)+
  theme(legend.position = "right",
        plot.title = element_text(size = rel(5), hjust = 1, vjust = 1),  
        plot.title.position = "panel",  
        legend.title = element_text(size = rel(2.2)),
        legend.text = element_text(size = rel(2.2)),
        plot.tag = element_text(size = rel(4)),
        axis.title.y=element_text(size=rel(4), colour = 'black'),
        axis.title.x=element_text(size=rel(4), colour = 'black'),
        axis.text.x=element_text(size=rel(4), colour = 'black'),
        axis.text.y=element_text(size=rel(4), colour = 'black'),
        panel.background = element_rect(fill = 'white', colour = 'black'),
        panel.grid.major = element_line(colour = "grey"),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)) +
  #ylab(expression(italic('FC')[''] *' (g water g soil' ^ '-1' * ')')) +
  ylab(expression(italic('SWC')['FC,t']))+
  xlab(expression (italic('DAD')))+
  labs(title = "LN-FDD")  
Fig2d

Fig2a.g <- ggplotGrob(Fig2a)
Fig2b.g <- ggplotGrob(Fig2b)
Fig2c.g <- ggplotGrob(Fig2c)
Fig2d.g <- ggplotGrob(Fig2d)
SPD <- cbind (Fig2a.g,Fig2b.g, size="max" )
FDD <- cbind (Fig2c.g,Fig2d.g, size="max" )
Fig2 <- rbind(SPD,FDD,size = 'max')

jpeg(filename = "../Fig/Fig2.png", 
     width = 16, height = 14, units = 'in', res = 1400)
grid.newpage()
grid.draw(Fig2)

grid.text("(a)", x = 0.1, y = 0.98, just = "left", gp = gpar(fontsize = 24, fontface = "bold"))
grid.text("(b)", x = 0.60, y = 0.98, just = "left", gp = gpar(fontsize = 24, fontface = "bold"))
grid.text("(c)", x = 0.1, y = 0.48, just = "left", gp = gpar(fontsize = 24, fontface = "bold"))
grid.text("(d)", x = 0.60, y = 0.48, just = "left", gp = gpar(fontsize = 24, fontface = "bold"))

dev.off()


cairo_pdf(filename = "../Fig/Fig2.pdf", 
          width = 16, height = 14)

grid.newpage()
grid.draw(Fig2)

grid.text("(a)", x = 0.1, y = 0.98, just = "left",
          gp = gpar(fontsize = 24, fontface = "bold"))

grid.text("(b)", x = 0.60, y = 0.98, just = "left",
          gp = gpar(fontsize = 24, fontface = "bold"))

grid.text("(c)", x = 0.1, y = 0.48, just = "left",
          gp = gpar(fontsize = 24, fontface = "bold"))

grid.text("(d)", x = 0.60, y = 0.48, just = "left",
          gp = gpar(fontsize = 24, fontface = "bold"))

dev.off()
##################### Evolution of Gs with DSI ########################
############## load data #################################################################### 
stat_all <- read.csv("../output/sunflower_clean.csv")
names(stat_all)
table(stat_all$Drought_trt)
table(stat_all$time)

gs_figure<- stat_all %>%
  filter(!Drought_trt %in% c("predrought_FDD", "predrought_SPD", "predrought_WW"))
table(gs_figure$Drought_trt)
table(gs_figure$time)

################## N levels and colours ########################################

N_values <- c(525, 560, 1575, 1680)

pal_N <- c(
  "#459B48",
  "#238B82",
  "#8055A6",
  "#40145F"
)

N_positions <- scales::rescale(N_values)

################## Statistical model ###########################################

model_gs <- lm(gs_420 ~ DSI, data = gs_figure)

anova(model_gs)

# Automatically extract the p-value
p_gs <- coef(summary(model_gs))["DSI", "Pr(>|t|)"]

p_label <- if (p_gs < 0.001) {
  "italic(P) < 0.001"
} else {
  sprintf("italic(P) == %.3f", p_gs)
}

################## Figure ######################################################

gs_DS <- ggplot(gs_figure, aes(x = DSI, y = gs_420)) +
  
  # Regression line only if significant
  {if (p_gs < 0.05)
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      colour = "black",
      fill = "darkgrey",
      alpha = 0.2,
      linewidth = 1
    )
  } +
  
  # Transparent points with dark outlines
  geom_point(
    aes(
      shape = factor(Drought_trt),
      fill = Cumulative_N_mg
    ),
    colour = "grey20",
    stroke = 0.6,
    size = 3.5
  ) +
  
  # Drought scenario shapes
  scale_shape_manual(
    values = c(24, 22, 21),
    name = "Drought Scenario"
  ) +
  
  # Continuous nitrogen gradient
  scale_fill_gradientn(
    colours = scales::alpha(pal_N, 0.6),
    values = N_positions,
    limits = range(N_values),
    breaks = c(525, 1100, 1680),
    name = "N level",
    guide = guide_colourbar(
      barheight = grid::unit(4, "cm"),
      order = 1
    )
  ) +
  
  # Drought scenario legend
  guides(
    shape = guide_legend(
      override.aes = list(fill = "white", size = 4),
      order = 2
    )
  ) +
  
  # Statistical significance
  annotate(
    "text",
    x = 0.2, y = 1.4,
    label = p_label,
    size = 5,
    parse = TRUE
  ) +
  
  # Axis labels
  labs(
    x = expression(italic(DSI)),
    y = expression(g[s] ~ (mol ~ H[2]*O ~ m^{-2} ~ s^{-1}))
  ) +
  
  theme_classic(base_size = 16) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.title   = element_text(size = 18, colour = "black"),
    axis.text    = element_text(size = 14, colour = "black"),
    axis.line    = element_line(linewidth = 0.8, colour = "black")
  )

gs_DS

 ############# Figure 3 ############################
ggsave("../Fig/Fig3.png",gs_DS,width = 6,height = 4,units = "in")
ggsave("../Fig/Fig3.tiff",gs_DS,width = 6,height = 4,units = "in", dpi = 600, compression="lzw")
ggsave(filename = "../Fig/Fig3.pdf",plot = gs_DS,device = cairo_pdf,width = 8,
  height = 6,units = "in",bg = "white")
################################### Figure 4 ##################################
theme_pub <- theme(
  axis.title = element_text(size = 18, colour = "black"),
  axis.text  = element_text(size = 14, colour = "black"),
  axis.line  = element_line(linewidth = 0.8),
  
  plot.tag = element_text(size = 20, face = "bold"),
  
  legend.title = element_text(size = 16),
  legend.text  = element_text(size = 14),
  
  plot.margin = margin(
    t = 8,
    r = 20,
    b = 8,
    l = 20,
    unit = "pt"))

betaleaf_plot_t4  <- betaleaf_plot_t4  + theme_pub
Ncost_plot_t4     <- Ncost_plot_t4     + theme_pub
Ecost_plot_t4     <- Ecost_plot_t4     + theme_pub
betaplant_plot_t4 <- betaplant_plot_t4 + theme_pub


Fig4 <- ((betaleaf_plot_t4 | Ncost_plot_t4) /
     (Ecost_plot_t4    | betaplant_plot_t4)) +
   plot_layout(
    guides = "collect",
    widths = c(1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "right",
    plot.tag = element_text(size = 20, face = "bold"))

Fig4

ggsave("../Fig/Fig4.png",Fig4,width = 12,height = 9,units = "in")
ggsave("../Fig/Fig4.tiff",Fig4,width = 12,height = 9,units = "in", dpi = 800, compression="lzw")


ggsave(filename = "../Fig/Fig4.pdf",plot = Fig4,device = cairo_pdf,width = 10,
       height = 6,units = "in",bg = "white")
##################### Figure S1 #########################################
fig_S1_subset = subset(gs_figure, Drought_trt %in% c("SPD", "FDD"))

FigS1 <- ggplot(data = fig_S1_subset,
                aes(x = Drought_trt, y = DSI, color = n_trt)) +
  
  geom_boxplot() +
  
  geom_jitter(aes(shape = Drought_trt), size = 3) +
  
  scale_shape_manual(values = c("FDD" = 17, "SPD" = 15),
                     guide = "none") +
  
  scale_color_discrete(name = "N levels") +
  
  # Test FDD vs SPD
  stat_compare_means(
    comparisons = list(c("FDD", "SPD")),
    method = "wilcox.test",
    label = "p.format"
  ) +
  
  theme(
    legend.position = "right",
    plot.title = element_text(size = rel(2.2)),
    legend.title = element_text(size = rel(1.5)),
    legend.text = element_text(size = rel(1.5)),
    plot.tag = element_text(size = rel(2)),
    axis.title.y = element_text(size = rel(2.2), colour = "black"),
    axis.title.x = element_text(size = rel(2.2), colour = "black"),
    axis.text.x = element_text(size = rel(2), colour = "black"),
    axis.text.y = element_text(size = rel(2), colour = "black"),
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.grid.major = element_line(colour = "grey")
  ) +
  
  ylab(expression(italic("DSI"))) +
  xlab("Drought Scenarios")
FigS1

ggsave("../Fig/FigS1.png",FigS1,width = 10,height = 7,units = "in")
ggsave("../Fig/FigS1.tiff",FigS1,width = 10,height = 6,units = "in", dpi = 600, compression="lzw")



