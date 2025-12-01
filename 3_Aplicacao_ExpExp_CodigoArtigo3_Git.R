# =====================================================================
# Pacotes --------------------------------------------------------------
# =====================================================================
library(paletteer)
library(tidyverse)
library(reda)
library(MASS)
library(xtable)

# =====================================================================
# Paleta de cores ------------------------------------------------------
# =====================================================================
cores <- paletteer_d("MoMAColors::Budnitz")[c(1, 3, 4)]
limites <- c("1", "5", "10")

# =====================================================================
# Dados ----------------------------------------------------------------
# =====================================================================
dados_expexp <- dados


gg = theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom" ,
    legend.box = "vertical",
    # legend.text = element_text(size = 8),   # tamanho do texto da legenda
    # legend.title = element_text(size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(size = 0.2),
    panel.border = element_blank(),
    strip.background = element_rect(colour = "lightgray", fill = "lightgray"),
    panel.spacing = unit(1, "lines")
  )

# =====================================================================
# 1. Análise descritiva ------------------------------------------------
# =====================================================================
FS <- dados_expexp %>%
  ggplot(aes(x = t, y = as.factor(S), color = factor(X))) +
  geom_point() +
  geom_vline(xintercept = 10, linetype = 2) +
  labs(
    x = "Time (weeks)",
    y = "Motors",
    colour = "Load intensity"
  ) +
  scale_color_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores
  ) +
  gg

FS

ggsave(
  filename = "1.A3_Dados_expexp.pdf",
  plot = FS,
  width = 8,
  height = 5,
  dpi = 600
)

# =====================================================================
# 2. Número médio observado de falhas ---------------------------------
# =====================================================================
dados <- dados_expexp %>%
  group_by(S) %>%
  mutate(Nt = row_number()) %>%
  ungroup()

dadosn <- dados %>%
  group_by(S) %>%
  mutate(Nt = row_number()) %>%
  ungroup() %>%
  group_by(S) %>%
  summarise(across(everything(), last), Nt = max(Nt)) %>%
  mutate(C = 0) %>%
  bind_rows(dados %>% mutate(C = 1)) %>%
  arrange(S, Nt)

# =====================================================================
# 3. Função de Custo Acumulado (MCF) ----------------------------------
# =====================================================================
MCF <- mcf(Recur(time = t, id = S, event = C) ~ X, data = dadosn)
plot(MCF, conf.int = TRUE)

MCF_t <- data.frame(
  t = MCF@MCF$time,
  MCF = MCF@MCF$MCF,
  X = MCF@MCF$X,
  LI = MCF@MCF$lower,
  LS = MCF@MCF$upper
)

dadosSimulado1 <- data.frame(dados %>% arrange(X, t), MCF_t)

# =====================================================================
# 4. Plot de N(t) vs Tempo e MCF --------------------------------------
# =====================================================================
Nt_ACF <- ggplot(data = dadosSimulado1, aes(x = t, y = Nt, fill = factor(X))) +
  geom_step(aes(color = factor(X), group = factor(S)), alpha = 0.3) +
  geom_step(aes(x = t.1, y = MCF, color = factor(X)), size = 1.4) +
  geom_ribbon(aes(x = t.1, ymin = LI, ymax = LS), alpha = 0.2) +
  labs(
    x = "Time (weeks)",
    y = expression(Lambda(t)),
    colour = "Load intensity"
  ) +
  scale_fill_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores,
    guide = "none"
  ) +
  scale_color_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores
  ) +
  gg

Nt_ACF

ggsave(
  filename = "2.A3_ACF_expexp.pdf",
  plot = Nt_ACF,
  width = 8,
  height = 5,
  dpi = 600
)

# =====================================================================
# 5. Definição de Funções ---------------------------------------------
# =====================================================================
funcoes <- function(rel) {
  
  # ---- Fator de aceleração ------------------------------------------
  if (rel == "exponencial") {
    fatorAce <- function(x, b0, b1) exp(b0 + b1 * x)
  } else if (rel == "potencia") {
    fatorAce <- function(x, b0, b1) x^b1 / b0
  } else if (rel == "arrhenius") {
    fatorAce <- function(x, b0, b1) exp(b0 - b1 / x)
  } else if (rel == "eyring") {
    fatorAce <- function(x, b0, b1) (1 / x) * exp(b0 - b1 / (1 / x))
  } else if (rel == "expExp") {
    fatorAce <- function(x, b0, b1) exp(b0 - exp(-b1 * x))
  } else if (rel == "eyrExp") {
    fatorAce <- function(x, b0, b1) {
      aux <- 1 / x
      exp(b0 - aux * exp(b1 * aux))
    }
  }
  
  # ---- Intensidade e Função Acumulada -------------------------------
  lambda <- function(t, x, kappa, b0, b1) {
    fa <- fatorAce(x, b0, b1)
    (kappa * fa) * (t * fa)^(kappa - 1)
  }
  
  Lambda <- function(t, x, kappa, b0, b1) {
    fa <- fatorAce(x, b0, b1)
    (t * fa)^kappa
  }
  
  tibble(lambda = list(lambda), Lambda = list(Lambda), FA = list(fatorAce))
}

# =====================================================================
# 6. Log-Verossimilhança ----------------------------------------------
# =====================================================================
logLik <- function(par, dados, tau, lambdaP, LambdaP) {
  b0 <- par[1]
  b1 <- par[2]
  kappa <- par[3]
  
  x <- model.matrix(~ X + S, data = dados) %>% as_tibble() %>% pull(X)
  x.sis <- model.matrix(~ X + S, data = dados) %>% unique() %>% as_tibble() %>% pull(X)
  t <- dados$t
  tau <- dados %>% group_by(S) %>% summarise(t = max(t)) %>% pull(t)
  
  lambdaAux <- lambdaP(t = t, x = x, kappa = kappa, b0 = b0, b1 = b1)
  LambdaAux <- LambdaP(t = tau, x = x.sis, kappa = kappa, b0 = b0, b1 = b1)
  
  ll <- sum(log(lambdaAux), na.rm = TRUE) + sum(-LambdaAux, na.rm = TRUE)
  if (!is.finite(ll) | is.na(ll)) ll <- -1e50
  
  return(ll)
}

# =====================================================================
# 7. Ajuste dos Modelos ------------------------------------------------
# =====================================================================
dadosSimulado <- dadosSimulado1

# ---- Modelo 1: ExpExp ------------------------------------------------
funcoes_definidasEE <- funcoes("expExp")
lambdaEE <- funcoes_definidasEE$lambda[[1]]
LambdaEE <- funcoes_definidasEE$Lambda[[1]]

mod_expexp <- optim(
  fn = logLik,
  par = c(1, .2, 1),
  hessian = TRUE,
  method = "L-BFGS-B",
  dados = dados_expexp,
  tau = tau,
  lambdaP = lambdaEE,
  LambdaP = LambdaEE,
  lower = c(rep(-Inf, 2), 1e-5),
  upper = rep(Inf, 3),
  control = list(fnscale = -1, parscale = c(1, 1, 1))
)

res_expexp <- tibble(
  Modelo = "Exp_Exponencial",
  parametro = c("beta_0", "beta_1", "kappa"),
  es = mod_expexp$par,
  se = sqrt(-diag(ginv(mod_expexp$hessian))),
  li = es - qnorm(0.975) * se,
  ls = es + qnorm(0.975) * se
)

# ---- Modelo 2: Exponencial ------------------------------------------
funcoes_definidasE <- funcoes("exponencial")
lambdaE <- funcoes_definidasE$lambda[[1]]
LambdaE <- funcoes_definidasE$Lambda[[1]]

mod_exponencial <- optim(
  fn = logLik,
  par = c(1, .2, 1),
  hessian = TRUE,
  method = "L-BFGS-B",
  dados = dados_expexp,
  tau = tau,
  lambdaP = lambdaE,
  LambdaP = LambdaE,
  lower = c(rep(-Inf, 2), 1e-5),
  upper = rep(Inf, 3),
  control = list(fnscale = -1, parscale = c(1, 1, 1))
)

res_exp <- tibble(
  Modelo = "Exponential",
  parametro = c("beta_0", "beta_1", "kappa"),
  es = mod_exponencial$par,
  se = sqrt(-diag(ginv(mod_exponencial$hessian))),
  li = es - qnorm(0.975) * se,
  ls = es + qnorm(0.975) * se
)

xtable(res_exp,digits = 3)
# =====================================================================
# 8. Critérios de Seleção de Modelo ------------------------------------
# =====================================================================
n <- length(dados$t)

selec <- tibble(
  Modelo = c("Exponential", "Exponential Exponenciada"),
  AIC = c(
    -2 * mod_exponencial$value + 2 * length(mod_exponencial$par),
    -2 * mod_expexp$value + 2 * length(mod_expexp$par)
  ),
  BIC = c(
    -2 * mod_exponencial$value + log(n) * length(mod_exponencial$par),
    -2 * mod_expexp$value + log(n) * length(mod_expexp$par)
  )
) %>%
  mutate(
    AICc = c(
      AIC[1] + (2 * length(mod_exponencial$par))^2 / (-n - length(mod_exponencial$par) - 1),
      AIC[2] + (2 * length(mod_expexp$par))^2 / (-n - length(mod_expexp$par) - 1)
    )
  )
xtable(selec)

# =====================================================================
# 8. Preparar dados para plots do ajuste (renomeando colunas p/ clareza)
# =====================================================================
dados_ajuste <- tibble(t = seq(0, 12, length.out = 200)) %>%
  crossing(X = c(1, 5, 10))

calcular_estimativas <- function(dados_base, mod, funcoes_definidas, nome_modelo) {
  b0 <- mod$par[1]; b1 <- mod$par[2]; kappa <- mod$par[3]
  
  dados_base %>%
    mutate(
      fa = funcoes_definidas$FA[[1]](X, b0, b1),
      L = funcoes_definidas$Lambda[[1]](t = t, x = X, kappa = kappa, b0 = b0, b1 = b1),
      l = funcoes_definidas$lambda[[1]](t = t, x = X, kappa = kappa, b0 = b0, b1 = b1),
      R = exp(-L),
      modelo = nome_modelo
    )
  
}

dados_estimado_expexp <- calcular_estimativas(dados_ajuste, mod_expexp, funcoes_definidasEE, "Exponentiated Exponential")
dados_estimado_exp <- calcular_estimativas(dados_ajuste, mod_exponencial, funcoes_definidasE, "Exponential")
dados_estimado_todos <- bind_rows(dados_estimado_exp, dados_estimado_expexp)

dados_estimado_expexp
# =====================================================================
# 9. Plots: da Intensidade de falha dos modelos ajustados
# =====================================================================
g.L <- ggplot() +
  geom_step(
    data = dadosn,
    aes(x = t, y = Nt, color = factor(X), group = factor(S)),
    alpha = 0.3
  ) +
  geom_line(
    data = dados_estimado_todos,
    aes(x = t, y = L, color = factor(X)),
    size = 1.3
  ) +
  facet_grid(~ modelo) +
  labs(x = "Time (weeks)", y = expression(hat(Lambda)(t)), colour = "Load intensity") +
  scale_color_manual(limits = limites, labels = c("Low", "Moderate", "High"), values = cores) +
  gg

g.L

ggsave(filename ="3.A3_L_expexp.pdf",
       plot = g.L,
       width=8,
       height=5,
       dpi=600)

# ================================================================================
# 10. Plots: da Intensidade de falha dos modelos ajustados vs Intensidade empirica
# ================================================================================
dados_est_expexp <- calcular_estimativas(dadosSimulado1, mod_expexp, funcoes_definidasEE, "Exponential Exponentiated")
dados_est_exp <- calcular_estimativas(dadosSimulado1, mod_exponencial, funcoes_definidasE, "Exponential")
dados_est_todos <- bind_rows(dados_est_exp, dados_est_expexp)


g2 <- dados_est_todos %>%
  ggplot(aes(x = L, y = MCF)) +
  geom_point(aes(color = as.factor(X)), size = 2, alpha = 0.7) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
  facet_wrap(~modelo, scales = "free", ncol = 2) +
  scale_color_brewer(palette = "Set1", name = "Temperatura") +
  theme_bw(base_size = 14) +
  labs(
    x = expression(hat(Lambda)(t)),
    y = expression(Lambda(t)),
    colour = "Load intensity"
  ) +
  scale_color_manual(limits = limites, labels = c("Low", "Moderate", "High"), values = cores) +
  gg

g2

ggsave(filename ="4.A3_Lvs.Lhat_expexp.pdf",
       plot   = g2,
       width  = 8,
       height = 5,
       dpi    = 600)








# =====================================================================
# Predição ----------------------------------------------------------------
# =====================================================================
# Confiabilidade para o próximo tempo de falha
# pegar o ultimo tempo de falha de cada sistema e fazer
# previsão para  póximas falhas.

# ---------------------------Plots: g(x)------------------------------------------

# Filtrando os utimos tempo de  falha para cada sistema
dado <- dados_est_expexp %>% 
  group_by(S) %>%
  filter(t == max(t)) %>% 
  ungroup() %>%
  mutate(Sistema = "Motors") %>% 
  arrange(S) %>% 
  mutate(B = factor(paste(Sistema, S), levels = unique(paste(Sistema, S)))) %>%
  rename(t_n = t)

# 2. Crie os tempos futuros e níveis de temperatura
dadost <- tibble(
  `t_n+1`  = seq(0, 2, length.out = 100)
) %>% 
  mutate(X = list(c(1,5,10))) %>%
  unnest(cols = X)

# 3. Faça a junção para associar cada tempo futuro `t_n1` com o último tempo de falha `t_n`
# e os dados do sistema (Sistema, B, FA, etc.)
dados_finais <- inner_join(dadost, dado, by = "X", relationship = "many-to-many") 

funcoes_definidas <- funcoes(rel = "expExp")
lambda <- funcoes_definidasEE$lambda[[1]]
Lambda <- funcoes_definidasEE$Lambda[[1]]
FA <- funcoes_definidasEE$FA[[1]]

# 1. Função para calcular a posição de x para y=0.5
find_x_for_y <- function(data) {
  approx(y = data$`t_n+1`, x = data$R.sist, xout = 0.5)$y
}


par = mod_expexp$par      
# CRIANDO BANCO DE DADOS
dados_finais <- dados_finais %>% 
  mutate(b0    = mod_expexp$par[1],
         b1    = mod_expexp$par[2],
         kappa = mod_expexp$par[3]
  )  %>% 
  mutate(fa = FA(X,b0,b1)) %>%
  mutate(R.sist = exp( Lambda(t_n, X, kappa, b0, b1)-
                         Lambda(`t_n+1`+ t_n, X, kappa, b0, b1) ) ) %>% 
  mutate(R.G = exp( Lambda(max(t_n), X, kappa, b0, b1) -
                      Lambda(`t_n+1`+ max(t_n), X, kappa,b0, b1))) %>% 
  mutate(L.G = -log(R.G)) %>% 
  nest(data = -S) %>%
  mutate(x_at_y0.5 = map_dbl(data, find_x_for_y)) %>%
  unnest(cols = c(data)) 


# ---------------------------Plots: R Geral------------------------------------------
RG = dados_finais %>% ggplot(aes(x=`t_n+1`,y=R.G, color=factor(X))) +
  geom_line(aes(x=`t_n+1`,y=R.G, color=factor(X)))+
  theme_grey(base_size = 16)+
  scale_color_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores  # Definindo a paleta de cores
  ) + theme(legend.position = "bottom")+gg+
  labs(x=expression(paste("Operation after ",t[n]== 10, " weeks")), 
       y=expression(hat(R)(t)),
       colour = "Load intensity");RG

ggsave(filename ="5.A3_R.estimado_expexp.pdf",
       plot = RG,
       width=8,
       height=6,
       dpi=600)

# ---------------------------Plots: L Geral------------------------------------------
LG = dados_finais %>% ggplot(aes(x=`t_n+1`,y= L.G, color=factor(X))) +
  geom_line(aes(x=`t_n+1`,y=L.G, color=factor(X)))+
  theme_grey(base_size = 16)+
  scale_color_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores # Definindo a paleta de cores
  ) + theme(legend.position = "bottom")+gg+
  labs(x=expression(paste("Operation after ",t[n]== 10, " weeks")), 
       y=expression(hat(Lambda)(t)),
       colour = "Load intensity");LG

ggsave(filename ="5.A3_L.estimado_expexp.pdf",
       plot = LG,
       width=8,
       height=6,
       dpi=600)

# ---------------------------Plots: R Por sistema------------------------------------------
R = dados_finais %>% 
  ggplot(aes(x =`t_n+1`, y = R.sist, color = factor(X))) +
  theme_grey(base_size = 16) +
  geom_line(aes(group = factor(S))) +
  facet_wrap(~B, ncol = 3) +
  geom_point(aes(x = x_at_y0.5, y = 0.5), color = "black", size = 1) +
  geom_segment(aes(x = 0, xend = x_at_y0.5, y = 0.5, yend = 0.5), 
               linetype = "dashed", color = "black") +
  geom_segment(aes(x = x_at_y0.5, xend = x_at_y0.5, y = min(R.sist), yend = 0.5),
               linetype = "dashed", color = "black") +
  scale_color_manual(
    limits = limites,
    labels = c("Low", "Moderate", "High"),
    values = cores
  )  +
  geom_label(aes(
    #label = sprintf("%.2f", x_at_y0.5),
    label = format(x_at_y0.5, digits = 2, nsmall = 2, decimal.mark = ","),
    x = x_at_y0.5 +.2, y = 0.5), 
    vjust = -0.2, color = "black", size = 3, label.size = 0.2
  ) + gg +
  labs(x = expression(paste("Funcionamento após último tempo de falha do motor")),
       y = expression(hat(R)(t)),
       colour = "Load intensity");R

ggsave(filename ="6.A3_R.estimado.sistema_expexp.pdf",
       plot = R,
       width=10,
       height=6,
       dpi=600)


# ---------------------------Plots: g(x)------------------------------------------
dados_gx = tibble(X = seq(0.001,30,l=1000)) %>% 
  mutate(  b0    = mod_expexp$par[1],
           b1    = mod_expexp$par[2],
           kappa = mod_expexp$par[3]
  ) %>%
  mutate( 
    fa = funcoes_definidasEE$FA[[1]](X, b0, b1)  ) 


pontos_especificos <- tibble(X = c(1,5,10)) %>%
  mutate(
    b0    = mod_expexp$par[1],
    b1    = mod_expexp$par[2],
    fa = funcoes_definidasEE$FA[[1]](X, b0, b1),
    carga = c("110%", "150%","200%"),                  # legenda associada
    label = sprintf("fa = %.3f", fa)                    # texto para os pontos
  )



gx = ggplot(dados_gx, aes(x = X, y = fa)) +
  geom_line(color = "black") +
  geom_point(data = pontos_especificos, aes(x = X, y = fa), color = "blue", size = 2) +
  #geom_text(data = pontos_especificos, aes(label = label), vjust = -1.2, size = 3.5) +
  geom_text(data = pontos_especificos, aes(label = carga), 
            vjust = 1,hjust=-.4, size = 5, color = "black") +
  labs(
    x = "Load intensity",
    y = quote( hat(g)(x) == exp~({hat(beta)[0]-e^{hat(beta)[1]*x}})) 
  )+gg;gx

ggsave(filename ="7.A3_gx_estimado_expexp.pdf",
       plot = gx,
       width=8,
       height=4,
       dpi=600)






