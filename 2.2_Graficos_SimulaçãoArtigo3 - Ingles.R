# =====================================================================
# Pacotes --------------------------------------------------------------
# =====================================================================
library(tidyverse)
library(ggplot2)
library(ggh4x)

gg = theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom" ,
    legend.box = "vertical",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(size = 0.2),
    panel.border = element_blank(),
    strip.background = element_rect(colour = "lightgray", fill = "lightgray"),
    panel.spacing = unit(1, "lines")
  )

# =====================================================================
# Dados --------------------------------------------------------------
# =====================================================================
# # Ler os dados simulados dos modelos referente ao Artido 3 ------
Res <- Res  %>%
  mutate(relacao = case_when(
    relacao == "eyrExp" ~ "`Exponentiated Eyring`",
    relacao == "expExp" ~ "`Exponentiated Exponential`",
    TRUE ~ relacao  # mantém o valor original caso não seja "eyrExp" ou "expExp"
  ))


# =====================================================================
# MAPE--------------------------------------------------------------
# =====================================================================
dados_long.bias <-  Res %>%  pivot_longer(
  cols = starts_with("MAPE"), 
  names_to = "MAPE_type", 
  values_to = "MAPE_value") %>% 
  separate(MAPE_type, into = c("MAPE", "type"), sep = "\\.", remove = FALSE) %>% 
  mutate(b1_label = paste0("beta[1] == ", b1)) %>% 
  mutate(type_label = case_when(
    type == "b0_hat" ~ "beta[0]",
    type == "b1_hat" ~ "beta[1]",
    type == "gamma_hat" ~ "gamma",
    type == "kappa_hat" ~ "kappa"
  ))

# Criar o gráfico
MAPE = dados_long.bias %>% filter(b1 != 1) %>% 
  ggplot( aes(x = N, y = MAPE_value,color = as.factor(S))) +
  geom_point(aes(shape = as.factor(S), color = as.factor(S)),stat = "identity") +
  geom_line(aes(linetype = as.factor(S), color = as.factor(S))) +
  scale_y_continuous(breaks = scales::pretty_breaks(n=3)) +
  scale_x_continuous(breaks = c(15,55,95)) +
  facet_nested(MAPE + type_label ~ relacao + b1_label,
               labeller = label_parsed,
               scales='free_y') +
  labs(
    title = "",
    x = "E(N)",
    y = "",
    color = "Nº of systems",
    shape = "Nº of systems",
    linetype = "Nº of systems"
  ) +
  ylim(0,0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("#A6CEE3", "#4B9CD3","#1F77B4")) +
  guides(
    color    = guide_legend(order = 1),
    shape    = guide_legend(order = 1),
    linetype = guide_legend(order = 1)
  )+gg ;MAPE

ggsave(filename='Simulacao_MAPEArtigo3.pdf', 
       plot=MAPE,
       device='pdf',
       scale=1, 
       width=10, 
       height=6)

# =====================================================================
# SRMSE --------------------------------------------------------------
# =====================================================================
dados_long_SRMSE <- Res %>% filter(b1 != 1)%>%
  pivot_longer( cols = starts_with("SRMSE"),names_to = "SRMSE_type", 
                values_to = "SRMSE_value") %>% 
  separate(SRMSE_type, into = c("SRMSE", "type"), sep = "\\.", remove = FALSE) %>% 
  mutate(b1_label = paste0("beta[1] == ", b1)) %>% 
  mutate(type_label = case_when(
    type == "b0_hat" ~ "beta[0]",
    type == "b1_hat" ~ "beta[1]",
    type == "gamma_hat" ~ "gamma",
    type == "kappa_hat" ~ "kappa"
  )) %>% mutate(SRMSE = "SRMSE")

# Criar o gráfico
SRMSE = dados_long_SRMSE %>% 
  ggplot( aes(x = N, y = SRMSE_value ,color = as.factor(S))) +
  geom_point(aes(shape = as.factor(S))) +
  geom_line(aes(linetype = as.factor(S))) +
  scale_y_continuous(breaks = scales::pretty_breaks(n=3)) +
  scale_x_continuous(breaks = c(15,55,95)) +
  facet_nested(SRMSE + type_label~relacao+b1_label,
               labeller = label_parsed,scales='free_y' ) +
  labs(
    title = "",
    x = "E(N)",
    y = "",
    color = "Nº of systems",
    shape = "Nº of systems",
    linetype = "Nº of systems"
  ) +
  ylim(1,1.7) +
  geom_hline(yintercept = 1, linetype = "dashed")+
  scale_color_manual(values = c("#A6CEE3", "#4B9CD3","#1F77B4")) +
  guides(
    color    = guide_legend(order = 1),
    shape    = guide_legend(order = 1),
    linetype = guide_legend(order = 1)
  )+gg;SRMSE


ggsave(filename='Simulacao_SRMSE_Artigo3.pdf', 
       plot=SRMSE, 
       device='pdf',
       scale=1, 
       width=10, 
       height=6) 

# =====================================================================
# PC --------------------------------------------------------------
# =====================================================================
dados_long.PC <- Res   %>% filter(b1 != 1)%>%pivot_longer(
  cols = starts_with("PC"), 
  names_to = "PC_type", 
  values_to = "PC_value") %>% 
  separate(PC_type, into = c("PC", "type"), sep = "\\.", remove = FALSE) %>% 
  mutate(b1_label = paste0("beta[1] == ", b1)) %>% 
  mutate(type_label = case_when(
    type == "b0" ~ "beta[0]",
    type == "b1" ~ "beta[1]",
    type == "gamma" ~ "gamma",
    type == "kappa" ~ "kappa"
  ))


# Criar o gráfico
PC = dados_long.PC  %>% 
  ggplot( aes(x = N, y = PC_value ,color = as.factor(S))) +
  geom_point(aes(shape = as.factor(S))) +
  geom_line(aes(linetype = as.factor(S))) +
  scale_y_continuous(breaks = scales::pretty_breaks(n=3)) +
  scale_x_continuous(breaks = c(15,55,95)) +
  facet_nested(PC+type_label~relacao+b1_label,labeller = label_parsed ) +
  labs(
    title = "",
    x = "E(N)",
    y = "",
    color = "Nº of systems",
    shape = "Nº of systems",
    linetype = "Nº of systems"
  ) +
  ylim(0.5, 1) +
  geom_hline(yintercept = 0.95, linetype = "dashed")+
  scale_color_manual(values = c("#A6CEE3", "#4B9CD3","#1F77B4")) +
  guides(
    color    = guide_legend(order = 1),
    shape    = guide_legend(order = 1),
    linetype = guide_legend(order = 1)
  )+gg;PC

ggsave(filename='Simulacao_PC_Artigo3.pdf', 
       plot=PC,
       device='pdf', 
       scale=1, 
       width=10, 
       height=6) 




