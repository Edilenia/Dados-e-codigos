# =====================================================================
# Pacotes --------------------------------------------------------------
# =====================================================================
library(tidyverse)

# =====================================================================
# Dados --------------------------------------------------------------
# =====================================================================
cores_base <- c("blue", "orange", "red")
color_palette <- colorRampPalette(cores_base)(7)

dados = tibble(
  x  = seq(0.001,8,l=1000),
  `beta[0]` = 2
) %>%
  mutate(
    `beta[1]` = list( c(-2,-1,-0.5,0,0.5,1,2))
  ) %>%
  unnest(cols = `beta[1]`) %>%
  mutate(
     aux = 1/x,
     `Exponentiated Exponential`   = (exp(`beta[0]`- exp(-`beta[1]`*x ))),
     `Exponentiated Eyring`        = (exp(`beta[0]` - aux*exp( `beta[1]`*aux )))
  )

dados.exp <-  dados %>% gather(key = fa, value = gx,
                               `Exponentiated Exponential`,
                               `Exponentiated Eyring`
)

# =====================================================================
# Grafico da função gx-------------------------------------------------
# =====================================================================
g = dados.exp  %>% ggplot2::ggplot(aes(x = x,y = gx)) +
  geom_line(aes(x = x,y = gx,colour = factor(`beta[1]`)) )+
  facet_wrap(~fa, ncol = 2) +
  coord_cartesian(ylim = c(0,8))+
  labs(x = "Acceleration level", y = expression(g(x)),
       colour = expression(beta[1])) +
  scale_color_manual(values = color_palette) +
  annotate("text", x = 7.5, y = 1, label = "beta[0] == 2", parse = TRUE)+
  guides(colour = guide_legend(title.position = "top", title.hjust = 0.5,ncol = 7))+
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom" ,
    legend.box = "vertical",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(size = 0.2),
    panel.border = element_blank(),
    strip.background = element_rect(colour = "lightgray", fill = "lightgray"),
    panel.spacing = unit(1, "lines")
  );g

ggsave(filename ="gx_Artigo3.pdf", 
       plot = g,
       width = 8, 
       height = 5, 
       dpi = 600)


