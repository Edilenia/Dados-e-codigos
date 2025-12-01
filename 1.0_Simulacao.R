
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
      (kappa / fa) * (t / fa)^(kappa - 1)
    }
    Lambda <- function(t, x, kappa, b0, b1) { 
      fa <- fatorAce(x, b0, b1)
      (t / fa)^kappa
}
  
  # RETORNA FUNÇÕES DEFINIDAS
  return(tibble(lambda = list(lambda), Lambda = list(Lambda), FA = list(fatorAce)))
}

# f <- funcoes(rel = 'exponencial')
# # Extraindo a função lambda
# lambda <- f$lambda[[1]]
# Lambda <- f$Lambda[[1]]
# # Extraindo a função fatorAce (opcional, se quiser verificar)
# fatorAce <- f$FA[[1]]


Design <-
  createDesign(
    N     =  c(15,35,55,75,95,105),       # número de falhas esperada
    S     =  c(9,15,24),                      # número de sistemas observados
   # kappa = 1.2, # c(0.5,1,1.5)[3],
    b0    = 5,
    b1    = c(-1,-0.5,0.5,1), # ,0.001
    tau   =  200,
    relacao = c('exponencial','potencia','arrhenius','eyring','expExp','eyrExp')[5:6]
  ) %>%
  mutate(
    funcoes = purrr::pmap( .l=list(relacao), .f=function(rel){ funcoes(rel) } )
  ) %>%
  unnest_legacy()

niveisX = c(0.65,0.85,1)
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

  niveisX = c(0.65,0.85,1)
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

 d = Generate(Design[2,])


d %>%
  group_by(S,X) %>%
  mutate(N=1:n()) %>%
  ggplot() +
  geom_step(aes(x=t, y=N, colour=factor(X), group=factor(S)))

# d %>%
#   group_by(S,X) %>%
#   mutate(N=1:n()) %>%
#   ggplot() +
#   geom_point(aes(x=t, y=S, colour=factor(X), group=factor(S)))



# fatorAce <- f$FA[[1]]
# 2/fatorAce(x=c(1,3,6), b0 = 0.5,b1 = 0.5)
# 
# 
# 
# 2/c(0.5,1,2)


logLik <- function(par, dados, tau, lambdaP, LambdaP) {
  
  niveisX = c(0.65,0.85,1)#c(0.5,1,3)  #
  b0 = par[1]
  b1 = par[2]
  kappa = (par[3])

  x = model.matrix(~X+S, data=dados) %>% as_tibble() %>% pull(X)
  x.sis = model.matrix(~X+S, data=dados) %>% unique() %>% as_tibble() %>% pull(X)
  t = dados$t
  tau = dados %>% group_by(S) %>% summarise(t=max(t)) %>% pull(t)
  
  lambdaAux = lambdaP(t=t, x=x, kappa=kappa, b0=b0, b1=b1)
  LambdaAux = LambdaP(t=tau, x=x.sis, kappa=kappa, b0=b0, b1=b1)
  
  logLambdaAux = as.numeric(log(lambdaAux));# if ( any(is.nan(logLambdaAux)) ) browser()
  logRAux = -as.numeric(LambdaAux)
  
  ll = sum( logLambdaAux, na.rm=TRUE ) + sum( logRAux, na.rm=TRUE )
  
  if( !is.finite(ll) | is.na(ll) ) { ll = -1e50 } # ; browser()

  return( ll )
}


# Passo 3: Definindo as funções Analyse ----
Analyse <- function(condition,dat,fixed_objects = NULL){
  niveisX = c(0.65,0.85,1) #c(0.5,1,2)#
  
  S     = condition$S
  b0    = condition$b0
  b1    = condition$b1
  beta  = c(b0,b1) # 
  kappa = condition$kappa
  tau   = rep(condition$tau,S)
  
  relacao     = condition$relacao
  lambda      = condition$lambda[[1]]
  Lambda      = condition$Lambda[[1]]
  
  dados = dat
  
      start = c(b0, b1, kappa) 
      
      lo    = start - 0.75*abs(start)
      up    = start + 0.75*abs(start)
      
      B = c(-lo,up)
      A = matrix(c(
        c(1,0,0),
        c(0,1,0),
        c(0,0,1),
        #
        c(-1,0,0),
        c(0,-1,0),
        c(0,0,-1)
      ),
      ncol=3, byrow=TRUE)
    
  se = NaN
  j = 0
  # browser()
  while ( any(is.nan(se)) ) {
    
    if ( j>0 ) { dados = Generate(condition) }
    # browser()
    
    mod <- tryCatch(
      
      optim(
        fn      = logLik,
        par     = start,
        hessian = TRUE,
        method  = 'L-BFGS',
        lambda  = lambda,
        Lambda  = Lambda,
        dados   = dados,
        lower   = lo,
        upper   = up,
        tau     = tau,
        control = list(fnscale=-1, parscale=c(1,1,1))
      ),
      error = function(x)NULL
    )
    
    es = mod$par; es #
    se = tryCatch(sqrt(-diag(solve(mod$hessian))), error=function(x)NULL); se
    
    j = j+1
    # print(j)
  }
  
  li = es-qnorm(0.975)*se
  ls = es+qnorm(0.975)*se
  # browser()
  

    b0    = es[1];      li.b0 = li[1];      ls.b0 = ls[1]
    b1    = es[2];      li.b1 = li[2];      ls.b1 = ls[2]
    kappa = es[3];   li.kappa = li[3];   ls.kappa = ls[3]
    
    #
    ret <- tibble(
      b0_hat    = b0, 
      b1_hat    = b1,
      kappa_hat = kappa, 
      
      li.b0     = li.b0,    ls.b0    = ls.b0,
      li.b1     = li.b1,    ls.b1    = ls.b1,
      li.kappa  = li.kappa, ls.kappa = ls.kappa,
      
      cont      = j
    )
  
  ret
}

Analyse(condition = Design[1,], dat = Generate(Design[1,]))


Summarise <- function(condition, results, fixed_objects = NULL) {
  
  b0    = condition$b0
  b1    = condition$b1
  kappa = condition$kappa

  #browser()
  B         = c(b0,b1,
                kappa)
  obs_MAPE  = tryCatch( apply(apply(results[,c("b0_hat",
                                               "b1_hat", 
                                               "kappa_hat")],MARGIN=1,FUN=function(x){ abs((x-B)/B) }),MARGIN=1,FUN=mean) )
  obs_RMSE  = tryCatch(SimDesign::RMSE(estimate=results[,c("b0_hat",
                                                           "b1_hat", 
                                                           "kappa_hat")], parameter=B, type='RMSE'), error = function(x)NA )
  obs_SRMSE = tryCatch(SimDesign::RMSE(estimate=results[,c("b0_hat",
                                                           "b1_hat", 
                                                           "kappa_hat")], parameter=B, type='SRMSE'), error = function(x)NA )# 
  
  PC.b0    <- tryCatch(ECR(CIs = na.omit(results[,c("li.b0","ls.b0")]), parameter = b0), error = function(x)NA )
  PC.b1    <- tryCatch(ECR(CIs = na.omit(results[,c("li.b1","ls.b1")]), parameter = b1), error = function(x)NA )
  PC.kappa <- tryCatch(ECR(CIs = na.omit(results[,c("li.kappa","ls.kappa")]), parameter = kappa), error = function(x)NA )
 
  
  ret <- c(
    MAPE     = obs_MAPE, 
    RMSE     = obs_RMSE,
    SRMSE    = obs_SRMSE,
    PC.b0    = PC.b0,
    PC.b1    = PC.b1,
    PC.kappa = PC.kappa
  )
  return(ret)
}

#+++++++++++
# Passo 5: Execultar a simulação -----
#+++++++++++
Res <- runSimulation(
  design       = Design,
  replications = 1000,
  generate     = Generate,
  analyse      = Analyse,
  summarise    = Summarise,
  parallel     = TRUE,
  ncores       = 20,
  packages     = c('tibble','maxLik',"tidyverse")
)

save(Res, 
     file = "Res_Simulacao_A3_Semfragilidade.Rdata")


