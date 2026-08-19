########################################################
############ Distancia vs Correlacion ###################
########################################################

library(ggplot2)
library(dplyr)

# Leer datos
data <- read.csv("PowervsOrdinals_Proportion.csv")

# Top 5 métodos
top5 <- c("backward_ISL_BIC",
          "forward_ISL_BIC",
          "Knockoff",
          "pvalues",
          "BH_padjust")

# Filtrar top 5
data_sub <- data %>%
  filter(Method %in% top5)

# Calcular distancia euclidiana
data_plot <- data_sub %>%
  mutate(
    Power = meanPower / 100,
    FDP   = meanFDP / 100,
    Distance = sqrt(FDP^2 + (1 - Power)^2)
  )

# Gráfica
ggplot(data_plot,
       aes(x = rho,
           y = Distance,
           color = Method,
           shape = Method,
           group = Method)) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  
##facet_wrap(~ Ordinals_Proportion, ncol = 3) +
  facet_wrap(~ Ordinals_Proportion,
             labeller = label_bquote(pi == .(Ordinals_Proportion)),ncol = 3) +
  
  scale_shape_manual(values = c(15,16,17,18,3)) +
  
  labs(
##  title = "Euclidean Distance vs Correlation",
    x = expression(rho),
    y = "Distancia euclideana"
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  ) +
  
  guides(
    color = guide_legend(nrow = 2),
    shape = guide_legend(nrow = 2)
  )