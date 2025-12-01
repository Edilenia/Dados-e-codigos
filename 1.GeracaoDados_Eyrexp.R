
# MODELO TEMPO DE FALHA ACELERADO com  intensidade PLP

# Pacotes----
library(SimDesign)
library(maxLik)
library(tidyverse)
library(ggridges)
library(patchwork)

library(tibble)
library(dplyr)
library(purrr)
library(ggplot2)
library(tidyr)

# ---
uu <- function(f, lower, upper, tol = 1e-8, maxiter =1000L, ...) {
  f.lower <- f(lower, ...)
  f.upper <- f(upper, ...)
  val <- .External2(stats:::C_zeroin2, function(arg) f(arg, ...),
                    lower, upper, f.lower, f.upper, tol, as.integer(maxiter))
  return(val[1])
}


funcoes <- function(rel){
  
  # DEFININDO O FATOR DE ACELERAÇÃO
  if (rel == 'exponencial') {
    fatorAce <- function(x, b0, b1) { exp(b0 + b1 * x) }
  } else if (rel == 'potencia') {
    fatorAce <- function(x, b0, b1) { x^b1 / b0 }
  } else if (rel == 'arrhenius') {
    fatorAce <- function(x, b0, b1) { exp(b0 - b1 / x) }
  } else if (rel == 'eyring') {
    fatorAce <- function(x, b0, b1) { (1 / x) * exp(b0 - b1 / (1 / x)) }
  } else if (rel == 'expExp') {
    fatorAce <- function(x, b0, b1) { exp(b0 - exp(-b1 * x)) }
  } else if (rel == 'eyrExp') {
    fatorAce <- function(x, b0, b1) { 
      aux <- 1 / x
      exp(b0 - aux * exp(b1 * aux))
    }
  }
  
  # DEFININDO lambda e Lambda de acordo com a aceleração e fragilidade
  lambda <- function(t, x, kappa, b0, b1) { 
    fa <- fatorAce(x, b0, b1)
    (kappa * fa) * (t * fa)^(kappa - 1)
  }
  Lambda <- function(t, x, kappa, b0, b1) { 
    fa <- fatorAce(x, b0, b1)
    (t * fa)^kappa
  }
  
  # RETORNA FUNÇÕES DEFINIDAS
  return(tibble(lambda = list(lambda), Lambda = list(Lambda), FA = list(fatorAce)))
}

 f <- funcoes(rel = 'eyrExp')
# # Extraindo a função lambda
# lambda <- f$lambda[[1]]
# Lambda <- f$Lambda[[1]]
# # Extraindo a função fatorAce (opcional, se quiser verificar)




Design <-
  createDesign(
    N     =  c(15,35,55,75,95,105)[5],       # número de falhas esperada
    S     =  c(9,15,24)[2],                      # número de sistemas observados
    #kappa = 3, # c(0.5,1,1.5)[3],
    b0    = 2,
    b1    = -.3, # ,0.001
    tau   = 5,
    relacao = c('exponencial','potencia','arrhenius','eyring','expExp','eyrExp')[6]
  ) %>%
  mutate(
    funcoes = purrr::pmap( .l=list(relacao), .f=function(rel){ funcoes(rel) } )
  ) %>%
  unnest_legacy()

# Criar tibble base
df <- tibble(X = seq(0.01, 10, length.out = 100)) %>% 
  mutate(
    b0 = Design$b0,
    b1 = Design$b1,
    gx = f$FA[[1]](X, b0, b1)
  )
pontos_especiais <- tibble(X = c(0.1, 0.4, 5)) %>% 
  mutate(
    b0 = Design$b0,
    b1 = Design$b1,
    gx = f$FA[[1]](X, b0, b1)
  )

ggplot(df) +
  geom_line(aes(x = X, y = gx)) +
  geom_point(data = pontos_especiais, aes(x = X, y = gx), 
             color = "red", size = 2)

niveisX = c(0.1, 0.4, 5)
Design =
  Design %>%
  mutate(
    kappa =
      purrr::pmap_dbl(.l=list(tau,b0,b1,N,Lambda), .f=function(TAU,B0,B1,NN,LAMBDA){
        fAux = function(x){ LAMBDA(t=TAU, x = mean(niveisX), kappa=x, b0=B0, b1=B1) - NN }
        aux = uu(f = fAux, tol = 1e-250, lower = 0, upper = 100)
        aux
      })
  )

mean(Design$kappa)


# Passo 2: Definindo as funções Generate-----
Generate <- function(condition, fixed_objects=NULL) {
  
  niveisX =  c(0.1, 0.4, 5)
  N       = condition$N
  S       = condition$S
  b0      = condition$b0
  b1      = condition$b1
  kappa   = condition$kappa
  tau     = condition$tau
  relacao = condition$relacao
  X       = rep(niveisX,each=S/3)
  Lambda  = condition$Lambda[[1]]
  
  dados = c()
  
  for ( s in 1:S ) {
    #
    t = 0
    i = 1
    
    while ( t[i]<tau ) {
      
      U = runif(n=1)
      D <- function(x){
        
        1 - exp( - Lambda(t=x+t[i], x=X[s],  kappa=kappa,  b0=b0, b1=b1) +
                   Lambda(t=t[i],   x=X[s],  kappa=kappa,  b0=b0, b1=b1) ) - U
      }
      
      d = tryCatch(uu(f = D, tol=1e-200, lower=1e-80, upper=tau), error=function(x)0);d
      
      
      t[i+1] = t[i]+d
      
      i = i+1
      #browser()
    }
    
    t = t[-1]
    if ( t[length(t)]>tau ) t = t[1:(length(t)-1)]
    
    dados = rbind(dados,data.frame(t=t, S=s, X=X[s], N=length(t)))
    
  }
  
  return(dados)
}

d = Generate(Design)
d %>%
  group_by(S,X) %>%
  mutate(N=1:n()) %>%
  ggplot() +
  geom_step(aes(x = t, y = N, 
                colour = factor(X), 
                group = factor(S)))

dados = d
save(dados,
     file = "dadosAplicacaoArtigo3_eyrexp.Rdata")



tibble(X=c(1,2,10)) %>%
  mutate(kappa=2, b1=-.5, b0=2) %>%
 # mutate( kappa=8, b1=-50, b0=-.5) %>%
  unnest_legacy() %>%
  mutate(t=list(seq(0,5,l=1000))) %>%
  mutate(funcoes = list(funcoes(rel = 'eyrExp'))) %>%
  unnest(cols = funcoes) %>%
  mutate(Lambda = purrr::pmap(.l=list(t,X,kappa,b0,b1,Lambda), .f=function(tempo,x,K,B0,B1,LL)
    LL(t=tempo,x=x,kappa=K,b0=B0,b1=B1)
  )) %>%
  unnest(cols = c('t','Lambda')) %>%
  ggplot() +
  geom_line(
    aes(x=t, y=Lambda, colour=factor(X)),
    linewidth=2
  ) +
  facet_wrap(~b1, ncol=5, scales='free')




