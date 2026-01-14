library(gifski)

#Paleta de cores usada
Paleta <- list(bg = "#222222", main = "#eeeeee", highlight = "#aa2233",bg2 = "#111111")

#Colore apenas o fundo do plot no R
#Literalmente dentro do retangulo da janela de plot
colore_bg_plot <- function(cor=Paleta$bg2)
{
  rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = cor)
}

#Interpola linearmente t entre a e b.
#t fica entre t1 e t2.
#Fora isso, sem comentarios, funcao extremamente popular.
lerp <- function(t,t1=0,t2=1,a=0,b=1)
return(a + (b-a)*((t-t1)/(t2-t1)))

#Recalcula a media

RBF <- function(x,x_,sigma=1,l=1)
  (sigma^2)*exp(-((x-x_)/l)^2)

constroi_mat_cov <- function(t,z,func_cov=RBF,sigma_amostra=0,...)
{
  #--------------------------------------------------
  #Aqui t e um vetor, um vetor com as entradas das amostras.
  #Mas tambem tem z, ele e a entrada do ponto que estamos olhando.
  #--------------------------------------------------
  #Tenho a variavel sigma_amostra, ela e o desvio padrao da
  # amostra, de modo em que se ela for multiplicada por uma matriz
  # identidade kxk, e somado na \Sigma_22 o modelo deixa de interpolar
  # a amostra.
  #--------------------------------------------------
  
  matriz <- outer(c(z,t),c(z,t),RBF,...)
  k <- length(z)
  n <- length(t)
  matriz[-(1:k),-(1:k)] <- matriz[-(1:k),-(1:k)] + diag(sigma_amostra,n,n)
  return(matriz)
}

Nova_media <- function(t,z,amostra,func_media,
  mat_cov,aquela_inversa = solve(mat_cov[-(1:k),-(1:k)]), k = length(z))
{
  #--------------------------------------------------
  #Tudo aqui esta seguindo os slides
  #Isso e a media de um unico ponto z
  #A variavel t (igualmente a funcao acima) e um vetor
  #Ela tem as entradas da amostra
  #Ja a variavel z e a mesma coisa porem e um unico ponto
  #--------------------------------------------------
  #Esse vetor e feito de modo em que "\mu_1=E[Y_z]"
  #E em diante "\mu_2=E[Y_t1]","\mu_3=E[Y_t2]" etc.
  #--------------------------------------------------
  #A matriz inversa calculada e a mesma nas duas formulas
  # entao usei ela como uma variavel que entra nessa funcao
  # pois vou deixar ela pre-calculada para poupar custo
  medias_antigas <- func_media(c(z,t))
  media_z_nova <- medias_antigas[1:k] + mat_cov[1:k,-(1:k)]%*%aquela_inversa%*%(amostra - medias_antigas[-(1:k)])
  #Caso a escolha de linhas e colunas nao faca sentido, olhe para os comentarios na funcao abaixo
  return(media_z_nova)
}

Nova_mat_cov <- function(mat,aquela_inversa = solve(mat[-(1:k),-(1:k)]),k)
{
  #--------------------------------------------------
  #A matriz \Sigma_11 tem as covariancias entre o vetor
  # x_1 com ele mesmo, mas x_1 e o vetor z onde ele tem
  # dimensoes kx1, e ele "comeca*" a partir do ponto 1,1
  # entao a matriz \Sigma_11 esta nas linhas (c(1:k),c(1:k))
  #--------------------------------------------------
  #A matriz \Sigma_12 tem as covariancias entre o vetor
  # x_1 com o vetor x_2, nesse caso o vetor x_1 tem um unico ponto
  # e o x_2 tem n pontos, a matriz de covariancias que sai
  # vai ter dimensao 1xn, mas ela "comeca*" a partir do ponto 1,2
  # entao \Sigma_12 esta nas linhas (c(1:k),c((k+1):(n+1))), no caso
  # eu usei (1:k,-(1:k)) pois indices negativos exclui aquele elemento.
  #--------------------------------------------------
  #O exato oposto vale para a \Sigma_21, ocupando as
  # linhas (c((k+1):(n+1)),c(1:k)) ou (-(1:k),1:k).
  #--------------------------------------------------
  #A matriz Sigma_22 tem nxn por ser a covariancia entre
  # os elementos de x_2, que tem n elementos, a matriz
  # comeca em 2,2. Ou seja, ela fica em: (c((k+1):(n+1)),c((k+1):(n+1)))
  # ou tambem (-(1:k),-(1:k))
  #--------------------------------------------------
  # ["comeca"*]: com comeca, eu quis dizer que o
  # elemento do topo esquerdo dela esta naquele ponto.
  return(mat[1:k,1:k] - mat[(1:k),-(1:k)]%*%aquela_inversa%*%mat[-(1:k),1:k])
}

#Teste para ver se as funcoes de media, de matriz de covariancia e de cores pro plot estao funcionando

#Valores "amostrados" completamente inventados.
valores_amostrados <- c(1.76,2.31,2.8,3.5,4.56,5.001)
t_amostrados <- c(10:15)

t_novo_z <- c(100:150)/10

#Minha priori da media.
#Um return(0) estava retornando o numero 0 mesmo quando x
# era um vetor, numeric(n) sempre cria um vetor numerico
# de tamanho n com zeros em todos elementos.
funcao_media <- function(x) return(numeric(length(x)))

#Minha priori da covariancia e a funcao RBF que ja foi criada la atras.

matriz_de_covariancia <- constroi_mat_cov(t_amostrados,t_novo_z)

media_nova <- Nova_media(t_amostrados,t_novo_z,
  valores_amostrados,funcao_media,matriz_de_covariancia)

nova_matriz <- Nova_mat_cov(matriz_de_covariancia,k=length(t_novo_z))

#Media:
print(media_nova)

#Variancia (unico elemento da matriz de cov)
print(nova_matriz)

#A diagonal principal dessa matriz de covariancias forma as variancias
# nos pontos de t_novo_z
desvios <- sqrt(abs(diag(nova_matriz)))
#Em alguns erros de arredondamento do computador alguns valores
# ficaram negativos, mas extremamente proximos de zero
# porisso peguei o valor absoluto antes da raiz

#Plotando a curva das novas medias:

#Plotando os pontos que "amostrei" (escolhi a dedo)
plot(x=t_amostrados,y=valores_amostrados,xlim=c(10,15),ylim=c(1.5,6),xlab="",ylab="")

#Linhas retas entre os varios pontos das medias calculadas
lines(x=t_novo_z,y=media_nova)

#Linhas tracejadas a 2 desvios acima e abaixo da media
lines(x=t_novo_z,y=media_nova + 2*desvios,lty=2,col="red")
lines(x=t_novo_z,y=media_nova - 2*desvios,lty=2,col="red")

#Agora vou fazer uma funcao que automatiza todo esse processo
# e que tambem deixa ele customizado para ficar bonito no slide

Desenha_processo <- function(medias,t_novo,t_amostra,amostra,desvio,
  cor.entre = "#aa223344",cor.borda=Paleta$highlight,cor.media=Paleta$main,...)
{
  #--------------------------------------------------
  #Medias e o vetor de medias para os varios "t_novo" pontos.
  #E t_amostra sao os pontos que a amostra esta (eixo x das amostras)
  #--------------------------------------------------
  #Vou desenhar da forma: uma curva para as medias,
  # outra curva para as medias +- desvio, caso seja 
  # algo como 2*desviopadrao no exemplo de teste que
  # fiz acima, entao desvio=2*desviopadrao
  #--------------------------------------------------
  #Minha ideia abaixo e fazer um poligono entre dentro do I.C.
  # entao por isso vou fazer o vetor de medias ser somado com o vetor de desvios
  # e depois para o vetor de medias estando de tras pra frente
  # eu subtrair o vetor de desvios tambem de tras pra frente
  #Isso vai formar os pontos no eixo y do poligono que vou colorir
  # definindo eles em uma forma que segue o sentido horario.

  
  par(mfrow=c(1,1),bg=Paleta$bg,col.axis=Paleta$main,
  col.main=Paleta$main,fg=Paleta$main,col.lab=Paleta$main,col.sub=Paleta$main)

  plot(0,type="n",main="",xlab="",ylab="",...)
  colore_bg_plot()

  poligono.y <- c(medias + desvio,rev(medias) - rev(desvio))
  poligono.x <- c(t_novo,rev(t_novo))

  polygon(poligono.x,poligono.y,col=cor.entre,border=cor.borda)
  lines(x=t_novo,y=medias,col=cor.media)

  points(t_amostra,amostra,col=cor.media)
}

#Testando com o mesmo exemplo acima

Desenha_processo(media_nova,t_novo_z,t_amostrados,valores_amostrados,2*sqrt(abs(diag(nova_matriz))),xlim=c(10,15),ylim=c(1,6))

# Gif n_1
#Primeiro gif na apresentacao inteira

ease_out_quint <- function(x) 1 - (1-x)^5

ease_in_out_cubic <- function(x)
{
  if(x<0.5)
    return(4*x^3)
  return(1 - ((-2*x + 2)^3)/2)
}

#Forca x ficar entre a e b.
clamp <- function(x,a=0,b=1) min(b,max(a,x))

#Vou usar os valores de teste acima, por isso nao estou colocando eles como argumento da funcao
anima <- function(fps,segundos,n=250)
{
  for(i in 1:(fps*segundos))
    {
    limx <- c(10,lerp(ease_out_quint(lerp(i,1,fps*segundos)),a=10.5,b=15))
    limy <- c(1.5,lerp(ease_out_quint(lerp(i,1,fps*segundos)),a=2.5,b=6))

    limx_do_desenho <- c(10,lerp(ease_in_out_cubic(lerp(i,1,fps*(segundos-1))),a=10.1,b=15))
    limx_do_desenho[2] <- clamp(limx_do_desenho[2],10,15)

    t_valores <- seq(from=limx_do_desenho[1],to=limx_do_desenho[2],length.out=n)

    matriz_de_cov <- constroi_mat_cov(t_amostrados,t_valores)

    media <- Nova_media(t_amostrados,t_valores,valores_amostrados,funcao_media,matriz_de_cov)

    mat_nova_cov <- Nova_mat_cov(matriz_de_cov,k=n)

    desv <- 2*sqrt(abs(diag(mat_nova_cov)))

    Desenha_processo(media,t_valores,t_amostrados,valores_amostrados,desv,xlim=limx,ylim=limy)
  }
}

save_gif(anima(fps=16,10),"Processos Gaussianos.gif",width=1200,height=600,delay=1/16,loop=FALSE)

# Imagem n_1
# Algumas imagens eu deixei o codigo direto no .qmd
# outras eu criei no console do R e salvei, mas qualquer coisa que 
# va levar muitas linhas de codigo eu deixei para criar aqui
#Criando uma regressao que nao interpola os pontos


set.seed(727)

t_amostra <- runif(20,0,1)

z <- seq(from=0,to=5,length.out=250)

#funcao para a regressao que eu quero demonstrar

func <- function(x) 1.9*x

amostra <- func(t_amostra) + rnorm(20,sd=0.4)

#Nao era necessario eu criar os pontos dessa forma, eu so queria
# usar numeros aleatorios para poupar o tempo de escolher manualmente

matriz_cov <- constroi_mat_cov(t_amostra,z,sigma=2.5,sigma_amostra = 2.5,l=0.24)

media <- Nova_media(t_amostra,z,amostra,funcao_media,matriz_cov)

matriz_cov <- Nova_mat_cov(matriz_cov,k=length(z))

desvios <- sqrt(abs(diag(matriz_cov)))

Desenha_processo(media,z,t_amostra,amostra,desvios,xlim=c(0.03,1),ylim=c(-0.75,2.2))

#Todos os numeros foram escolhidos a mao sem intencao de melhorar o ajuste do modelo
# foram escolhidoslwd=2, apenas por questoes esteticas.

# Imagem n_2

par(mfrow=c(1,1),bg=Paleta$bg,col.axis=Paleta$main,
  col.main=Paleta$main,fg=Paleta$main,col.lab=Paleta$main,col.sub=Paleta$main)
plot(0,type="n",main="",xlab="",ylab="",xlim=c(10,15),ylim=c(1,6))
colore_bg_plot()

lines(x=t_novo_z,y=media_nova,col=Paleta$main)

lines(x=t_novo_z,y=media_nova + 2*desvios,lwd=2,lty=2,col=Paleta$highlight)
lines(x=t_novo_z,y=media_nova - 2*desvios,lwd=2,lty=2,col=Paleta$highlight)

# Gif n_2
# Mostrando a apriori mudar para aposteriori

#Lemniscata de bernoulli:https://en.wikipedia.org/wiki/Lemniscate_of_Bernoulli#Equations
lemniscata <- function(t,a=1) return(c(1,sin(2*pi*t))*a*cos(2*pi*t)/(1+sin(2*pi*t)^2))

anima <- function(fps,seg1=2,seg2=8)
{
  #Denovo vou escolher valores arbitrarios para a amostra
  z <- c((-500):500)/100
  par(mfrow=c(1,1),bg=Paleta$bg,col.axis=Paleta$main,
    col.main=Paleta$main,fg=Paleta$main,col.lab=Paleta$main,col.sub=Paleta$main)
  for(i in 1:(fps*seg1))
    {
    plot(0,type="n",xlab="",ylab="",ylim=c(-4,4),xlim=c(-5,5),sub="")
    colore_bg_plot()
    rect(-5,-2,5,2,col = "#aa223344",border=Paleta$highlight)
    lines(x=c(-5,5),y=c(0,0),col=Paleta$main,lwd=1)
  }

  for(k in 1:(fps*seg2))
    {
    v <- lerp(k,t1=1,t2=(fps*seg2))
    ponto_na_lemniscata <- lemniscata(v,a=4)
    amostra <- ponto_na_lemniscata[2]
    amos_t <- ponto_na_lemniscata[1]

    ma_cov <- constroi_mat_cov(amos_t,z)
    media <- Nova_media(amos_t,z,amostra,funcao_media,ma_cov)
    ma_cov <- Nova_mat_cov(ma_cov,k=length(z))
    desv <- 2*sqrt(abs(diag(ma_cov)))
    
    Desenha_processo(media,z,amos_t,amostra,desv,ylim=c(-4,4),xlim=c(-5,5))
  }
}

save_gif(anima(fps=16,seg1=2,seg2=8),"Priori atualizando.gif",width=1200,height=600,delay=1/16)

# Gif n_3
# Animacao do plot de covariancias

RBF <- function(x,y,l=1,sigma=1) sigma*exp(-((x-y)/l)^2)
x <- seq(from=-2,to=2,by=0.05)

covariancia_plot <- function(L)
{
  par(mfrow=c(1,1),bg=Paleta$bg,col.axis=Paleta$main,
col.main=Paleta$main,fg=Paleta$main,col.lab=Paleta$main,col.sub=Paleta$main)
  valores <- outer(x,x,RBF,l=L)
  image(valores,col = hcl.colors(10,"viridis"),main=paste("Valor atual de L:",round(L,5)),xlab="x",ylab="x'",cex.main=2)
}

anima <- function(fps,seg1=8,seg2=2.5,seg3=5,L1=1,L2=10)
{
  #fps*seg1 = frames por segundo vezes a qtd em segundos
  #Ou seja, iguala a qtd de frames que preciso pra durar
  #"seg1" segundos.
  for(i in 1:fps*seg1)
    covariancia_plot(L=L1)
  for(j in 1:fps*seg2)
    covariancia_plot(L=lerp(t=ease_in_out_cubic(lerp(t=j,t1=1,t2=fps*seg2)),a=L1,b=L2))
  for(k in 1:fps*seg3)
    covariancia_plot(L=L2)
  for(l in 1:fps*seg2)
    covariancia_plot(L=lerp(t=ease_in_out_cubic(lerp(t=l,t1=1,t2=fps*seg2)),a=L2,b=L1))
}

save_gif(anima(fps=8),"Plot covariancias.gif",width=800,height=800,delay=1/8)

# Gif n_4

# Animacao mostrando o numero de dimensoes aumentando\

anima <- function(fps,seg=10)
{
  valores_amostrados <- c(1.76,2.31,2.8,3.5,4.56,5.001)
  t_amostrados <- c(10:15)
  for(i in 1:(fps*seg))
    {
    qtd = round(lerp(ease_in_out_cubic(lerp(i,t1=1,t2=fps*seg)),a=7,b=50))

    t_novo_z <- seq(from=10,to=15,length.out=qtd)
    matriz_de_covariancia <- constroi_mat_cov(t_amostrados,t_novo_z)
    media_nova <- Nova_media(t_amostrados,t_novo_z,
    valores_amostrados,funcao_media,matriz_de_covariancia)
    nova_matriz <- Nova_mat_cov(matriz_de_covariancia,k=length(t_novo_z))
    desvios <- sqrt(abs(diag(nova_matriz)))

    Desenha_processo(media_nova,t_novo_z,t_amostrados,
      valores_amostrados,2*sqrt(abs(diag(nova_matriz))),xlim=c(10,15),ylim=c(1,6))
    legend("topleft",legend=paste("n =",qtd),col=Paleta$bg,border=Paleta$main,cex=3)
  }
}

save_gif(anima(fps=16,seg=10),"n-dimensoes.gif",width=1200,height=600,delay=1/16)
