########Grafica variando p, Power vs p#######

library(dplyr)
library(ggplot2)

data <- read.csv("Results_all_methods_p.csv")

data_sub <- data %>%
##filter(Method %in% c("SCAD","pvalues","Knockoff","backward_ISL_BIC","forward_ISL_BIC"),  #Metodos baja dimension
  filter(Method %in% c("SCAD","Lasso","Knockoff"),       #Metodos alta dimension
      ## p %in% c(100, 200))         ##Regimen de baja dimension
         p %in% c(300, 400, 500))    ##Regimen de alta dimension

ggplot(data_sub,
       aes(x = p,
           y = meanPower,
           color = Method,
           shape = Method,
           linetype = Method,
           group = interaction(Method, Ordinals_Proportion))) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  
  facet_wrap(~ Ordinals_Proportion,
             labeller = label_bquote(pi == .(Ordinals_Proportion)),ncol = 3) +
  
  scale_shape_manual(values = c(15,16,17,18,3)) +
  
  labs(
    ###title = "Power vs Number of Predictors (rho = 0.8)",
    x = "Número de predictores (p)",
    y = "Potencia estadística promedio (%)"
  ) +
  
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face="bold")
  ) +
  
  guides(
    color = guide_legend(nrow = 2),
    shape = guide_legend(nrow = 2),
    linetype = guide_legend(nrow = 2)
  )