########################################################
############ Grafica variando p, power vs fdp #################
########################################################

library(ggplot2)
library(dplyr)

# Leer datos
data <- read.csv("Results_all_methods_p.csv")

# Top 5 métodos
top5 <- c("SCAD","Lasso","Knockoff")

# Filtrar métodos
data_sub <- data %>%
  filter(Method %in% top5,
         ##  p %in% c(100, 200))
         p %in% c(300, 400, 500))
# Variables normalizadas
data_plot <- data_sub %>%
  mutate(
    Power = meanPower / 100,
    FDP   = meanFDP / 100,
    Distance = sqrt(FDP^2 + (1 - Power)^2)
  )

# Gráfica
ggplot(data_plot,
       aes(x = FDP,
           y = Power,
           color = Method,
           shape = Method,
           group = Method)) +
  
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  
  # Punto óptimo
  geom_point(aes(x = 0, y = 1),
             inherit.aes = FALSE,
             color = "black",
             shape = 8,
             size = 4) +
  
  ##facet_wrap(~ p, ncol = 3) +
  facet_wrap(~ p,
             labeller = label_bquote(p == .(p)),ncol = 3) +
  
  
  scale_x_continuous(
    limits = c(0,1),
    breaks = seq(0,1,0.2)
  ) +
  
  scale_y_continuous(
    limits = c(0,1),
    breaks = seq(0,1,0.2)
  ) +
  
  scale_shape_manual(values = c(15,16,17,18,3)) +
  
  labs(
    ##title = "Power vs FDP by Dimension (rho = 0.8)",
    x = "Tasa de falsos descubrimientos",
    y = "Potencia estadística promedio"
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
