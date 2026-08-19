#########################################   
### Grafica variando rho, fdp vs rho ############

library(ggplot2)
data <- read.csv("PowervsOrdinals_Proportion.csv")

top5 <- c("backward_ISL_BIC",
          "forward_ISL_BIC",
          "Knockoff",
          "pvalues",
          "BH_padjust")

data_sub <- data %>%
  filter(Method %in% top5)

plot_power <- ggplot(data_sub,
                     aes(x = Ordinals_Proportion,
                         y = meanPower,
                         color = Method,
                         linetype = Method,
                         shape = Method,
                         group = Method)) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  
  ##facet_wrap(~ rho, nrow = 2) +
  facet_wrap(~ rho,
             labeller = label_bquote(rho == .(rho)),ncol = 3) +
  
  
  scale_shape_manual(values =
                       c(15,16,17,18,3)) +
  
  labs(
    ##  title = "Power vs Ordinal Proportion for Different Correlation Levels",
    x = "Proporción de variables ordinales",
    y = "Potencia estadística promedio (%)"
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face="bold"),
    plot.title = element_text(face="bold")
  ) +
  
  guides(
    color = guide_legend(nrow = 2),
    shape = guide_legend(nrow = 2),
    linetype = guide_legend(nrow = 2)
  )

plot_power