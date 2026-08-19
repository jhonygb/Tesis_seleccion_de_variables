########################################################
############ Distancia vs Numero de predictorres ##########
########################################################

library(ggplot2)
library(dplyr)

# Leer datos
data <- read.csv("Results_all_methods_p.csv")

##top5 <- c("SCAD","pvalues","Knockoff","backward_ISL_BIC","forward_ISL_BIC")  #Metodos baja dimension
top5 <- c("SCAD","Lasso","Knockoff")   #Metodos alta dimension

# Filtrar métodos
data_sub <- data %>%
  filter(Method %in% top5,
      ## p %in% c(100, 200))         ##Regimen de baja dimension
         p %in% c(300, 400, 500))    ##Regimen de alta dimension

# Distancia euclidiana
data_plot <- data_sub %>%
  mutate(
    Power = meanPower / 100,
    FDP   = meanFDP / 100,
    Distance = sqrt(FDP^2 + (1 - Power)^2)
  )

# Gráfica
ggplot(data_plot,
       aes(x = p,
           y = Distance,
           color = Method,
           shape = Method,
           linetype = Method,
           group = Method)) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  

  facet_wrap(~ Ordinals_Proportion,
             labeller = label_bquote(pi == .(Ordinals_Proportion)),ncol = 3) +
  
  
  scale_shape_manual(values = c(15,16,17,18,3)) +
  
  labs(
    ##title = "Euclidean Distance vs Number of Predictors (rho = 0.8)",
    x = "Número de predictores (p)",
    y = "Distancia euclidiana"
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
    shape = guide_legend(nrow = 2),
    linetype = guide_legend(nrow = 2)
  )