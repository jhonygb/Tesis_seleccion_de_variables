#################################################
########## Grafica variando p, FDP vs p #########

ggplot(data_sub,
       aes(x = p,
           y = meanFDP,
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
    ##title = "FDP vs Number of Predictors (rho = 0.8)",
    x = "Número de predictores (p)",
    y = "Tasa de falsos descubrimientos (%)"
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