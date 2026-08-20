#########################################
### análise de efeitos de prioridade  ###
#########################################
library(tidyr) # for dcast
library(ggplot2)
library(stringr)
library(readxl)
library(dplyr)
library(reshape2)

### Pacotes análises
library(ggplot2)
library(MuMIn)
library(DHARMa)
library(glmmTMB)
library(mvabund)
library(visreg)
library(vegan)
library(lme4)
library(multcomp)

### Importação dos dados

#Precisa limpar os dados, padronizar e tirar espaços nos nomes das espécies

setwd("C:/Users/soofi/OneDrive/Documentos/Doutorado UFSC 23-28/Cap 2/priority_effects")
vegetation <- read_excel("vegetação_javali.xlsx", sheet = "vegetação 24-25")

length(unique(vegetation$species)) #conferindo numero de espécies

# Transformando em fator algumas colunas
vegetation$area <- as.factor(vegetation$area)
vegetation$plot <- as.factor(vegetation$plot)
vegetation$year <- as.factor(vegetation$year)

#criando coluna com a nomenclatura completa dos locais
vegetation$square <- paste(vegetation$area, vegetation$plot, sep = "")

##PADRONIZAÇÃO DADOS##
# Removendo espaços depois do nome das espécies
vegetation$species <- trimws(vegetation$species)

# Resolvendo nomes com maiúsculas e minúsculas
vegetation$species <- str_to_sentence(vegetation$species) 

# Substituir "." por " " em cada elemento da lista
vegetation$species <- gsub("\\.", " ", vegetation$species)

# Usar gsub com expressão regular para remover "sp" apenas quando estiver isolado
vegetation$species <- gsub("\\bsp\\b", "", vegetation$species)

# Remover espaços extras que podem ter ficado após a remoção de "sp"
vegetation$species <- trimws(vegetation$species)

# Usar gsub com expressão regular para remover "cf" 
vegetation$species <- gsub("\\bcf\\b", "", vegetation$species)

# Remover espaços extras que podem ter ficado após a remoção de "cf"
vegetation$species <- trimws(vegetation$species)

# Exibir a lista modificada
print(vegetation$species)

length(unique(vegetation$species)) #conferindo num de espécies, só houve uma redução de 2 espécies após a padronização

sort(unique(vegetation$species))

# Juntando os dados por quadrado
spp_plot <- dcast(vegetation,
                  square ~ year ~ species, 
                  value.var="coverage",
                  fun.aggregate=sum)

str(spp_plot)
# Removendo espaços depois do nome das espécies
#names(vegetation)[5:ncol(vegetation)] <- 
#  trimws(names(vegetation)[5:ncol(vegetation)])

# Deixar a primeira letra dos nomes com maiúsculo
#names(vegetation)[5:ncol(vegetation)] <- 
#  str_to_sentence(trimws(names(vegetation)[5:ncol(vegetation)]))

# Garantir que colunas de espécies são numéricas
#vegetation[, 5:ncol(vegetation)] <- lapply(
# vegetation[, 5:ncol(vegetation)],
#  function(x) as.numeric(as.character(x))
#)


### Removendo dados desnecessários
names(spp_plot)

remover <- c("Rocha", "Solo", "Necromassa")

spp_plot <- spp_plot[, !names(spp_plot) %in% remover]

names(spp_plot)
str(spp_plot)

#Salvar em rds na pasta 'Efeitos de prioridade"
#saveRDS(spp_plot, "C:/Users/soofi/OneDrive/Documentos/Doutorado UFSC 23-28/Cap 2/análises efeitos de prioridade")

### Calcular riqueza de espécies
#Calculando a riqueza de cada quadrado
library(vegan)
library(tidyr)

str(spp_plot)

richness <- specnumber(spp_plot[, 1:ncol(spp_plot)])
max(richness)
min(richness)

rich_df <- data.frame(
  square_2 = spp_plot$square_2,
  richness = richness
)

data <- merge(env, rich_df, by = "square_2", all.x = TRUE)
data <- as.data.frame(data)
str(data)

rm(richness)
rm(rich_df)

# Carregar o pacote
library(openxlsx)

#Salvar em rds na pasta 'Análises estadísticas"
saveRDS(data,
        "C:/Users/soofi/OneDrive/Documentos/Doutorado UFSC 23-28/Cap 1/Analises-cap-1/Análises estadísticas/data.rds")


data <- readRDS("data.rds")
str(data)

#arrumando dados
str(species)
species$block <- as.factor(species$block) 
species$treat <- as.factor(species$treat) 
species$square <- as.factor(species$square) 

#calculando a riqueza de espécies e cobertura por unidade amostral
species_cov <- apply(species[,-c(1:3)], 1, sum)
data_species <- data.frame(species, richness, species_cov)

richness <- specnumber(species[,-c(1:3)])
richness

#explorando  os dados
plot(species_cov ~ treat, data = data_species)
plot(species_cov ~ block, data = data_species)

plot(richness ~ treat, data = data_species)
plot(richness ~ block, data = data_species)

hist(species_cov)
hist(richness)

#juntando todos os blocos
ggplot(data_species, aes(x = treat, y = species_cov)) + 
  geom_boxplot() +
  facet_wrap(~ block)

ggplot(data_species, aes(x = treat, y = richness)) + 
  geom_boxplot() +
  facet_wrap(~ block)

### CONSTRUINDO MODELOS ###
#Modelos lineares mistos (LMM) incluindo a cobertura como variável resposta
modelo1 <- lmer(species_cov ~ treat + (1|block), 
                data=data_species)

summary(modelo1)
visreg(modelo1)

#DHARMa para validar o modelo
res.modelo1 <- simulateResiduals(fittedModel = modelo1, n = 250)
plot(res.modelo1)
testResiduals(res.modelo1)

#test post hoc para ver diferenças entre os tratamentos 
teste_1 <- glht(modelo1, linfct = mcp(treat = "Tukey"))
summary(teste_1) #não houve diferenças entre tratamentos (p > 0.05)

#Modelos lineares mistos (LMM) incluindo a riqueza de espécies como variável resposta
modelo2 <- lmer(richness ~ treat + (1|block), 
                data=data_species)

summary(modelo2)

visreg(modelo2)
#test post hoc para ver diferenças entre os tratamentos 
teste_2 <- glht(modelo2, linfct = mcp(treat = "Tukey"))
summary(teste_2)

##Obs: os resultados do LMM demonstrou que não houve efeito dos tratamentos tanto
#para a cobertura quanto para a riqueza de espécies. Esse resultado poderia estar demonstrando
#alguns cenários possíveis, 1) o tempo entre semeadura e amostragem talvez não foi suficiente para
#as espécies germinarem e ver diferenças em algum dos tratamentos, 2) as espécies semeadas apresentam 
#baixas taxas de germinação, dando a oportunidade de outras mais adaptadas se estabelecerem mais rápido e 
#cobrindo as parcelas de forma homogenea ou 3) teriamos um baixo numero de blocos o que 
#dificulta um pouco pro modelo achar padrões mais contrastantes (lembrando que a variável aleatória precisa
#de ser de um valor mínimo de 5), isso pode ser questionado pela banca. 
#De todas formas são resultados interessantes que abrem um caminho de discussões...

#Testando com modelos lineares generalizados mistos (GLMM) incluindo a cobertura como variável resposta
modelo3 <- glmmTMB(species_cov ~ treat + (1|block), 
                   data=data_species, family= "gaussian")

#DHARMa para validar o modelo
res.modelo3 <- simulateResiduals(fittedModel = modelo3, n = 250)
plot(res.modelo3)
testResiduals(res.modelo3)

summary(modelo3)

#post hoc test para ver diferenças entre os tratamentos 
teste_3 <- glht(modelo3, linfct = mcp(treat = "Tukey"))
summary(teste_3)

#GLMM incluindo a riqueza de espécies como variável resposta
modelo4 <- glmmTMB(richness ~ treat + (1|block), 
                   data=data_species, family= "gaussian")

#DHARMa para validar o modelo
res.modelo4 <- simulateResiduals(fittedModel = modelo4, n = 250)
plot(res.modelo4)
testResiduals(res.modelo4)

summary(modelo4)

teste_4 <- glht(modelo4, linfct = mcp(treat = "Tukey"))
summary(teste_4)

##Resultados similares que o LMM. 

######## Análise de coordenadas principais (PCoA) ########
#para ver a influencia dos tratamentos na composição de espécies
library(vegan)
library(tidyverse)
library(ape)

## Padronização dos dados com Hellinger
spe.hel <- decostand(x = species[,-c(1:3)], method = "hellinger") 

## Cálculo da matriz de distância com método Bray-Curtis
spe.dis <- vegdist(x = spe.hel, method = "bray") 

# Primeiro, preparamos as permutações

perm.ctrl <- how(
  within=Within(type="free"), 
  plots=Plots(strata=species$block, type="free"),
  nperm=9999)

perm <- shuffleSet(nrow(species), control = perm.ctrl)

# preparando uma tabela para verificar o esquema de permutações
df <- data.frame(observado=species$block, 
                 permutado_block=species$block[perm[1,]])
head(df)

## Cálculo da PERMANOVA para ver influencia dos tratamentos na composição de espécies
perm.spe <- adonis2(spe.dis ~ treat, data = species, permutations = perm)
perm.spe #os tratamentos não indicaram diferenças na composição de espécies (p > 0.913)

round(sum(perm.spe$R2[1:2])) # R² total do modelo final

## Agora realizamos a PCoA para poder criar o gráfico de ordenação
pcoa.spe <- pcoa(D = spe.dis, correction = "cailliez")

## Porcentagem de explicação do Eixo 1
100 * (pcoa.spe$values[, 1]/pcoa.spe$trace)[1]
#> [1]  48.26395

## Porcentagem de explicação dos Eixo 2
100 * (pcoa.spe$values[, 1]/pcoa.spe$trace)[2]
#> [1] 14.55306

## Porcentagem de explicação acumulada dos dois primeiros eixos 
sum(100 * (pcoa.spe$values[, 1]/pcoa.spe$trace)[1:2])
#> [1] 62.81701

## Selecionar os dois primeiros eixos
eixos <- pcoa.spe$vectors[, 1:2]

## Juntar com algum dado categórico de interesse para fazer a figura
pcoa.dat <- data.frame(treatment = species$treat, eixos)

### Gráfico biplot da PCoA
minha_paleta <- c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00") 

ggplot(pcoa.dat, aes(x = Axis.1, y = Axis.2, fill = treatment, 
                     color = treatment, shape = treatment)) +
  geom_point(size = 4, alpha = 0.7) + 
  scale_shape_manual(values = c(21, 22, 23, 24)) + 
  scale_color_manual(values = minha_paleta) + 
  scale_fill_manual(values = minha_paleta) + 
  labs(x = "PCO 1 (49.11%)", y = "PCO 2 (14.30%)") + 
  geom_hline(yintercept = 0, linetype = 2) + 
  geom_vline(xintercept = 0, linetype = 2)

#no grafico da PCoA podemos ver bastante dispersão dos tratamentos, sem um padrão claro de agrupamento,
#o que sugere que os tratamentos foram bastante similares. 
#Confesso que é a minha primeira vez fazendo uma PCoA então vou continuar trabalhando para achar uma melhor
#forma de representar os resultados. 

##### TESTANDO A INFLUENCIA DOS TRATAMENTOS NA COMPOSIÇÃO A PARTIR DE NMDS ########
# Realizamos uma nMDS, utilizando a matriz transformada com o metodo Hellinger usada na PCoA
spe.dhel.nmds <- metaMDS(comm=spe.hel, distance="bray",k=2)

# Gráfico de ordenação nMDS
plot(spe.dhel.nmds, disp="species", type="n")
with(spe.dhel.nmds, points(spe.dhel.nmds, display = "sites", 
                           cex = 0.5, pch = 19, col = "black"))
ordiellipse(spe.dhel.nmds, species$treat, scaling="symmetric", col=minha_paleta, draw="pol", 
            label=F, alpha=0.5, border=minha_paleta)
orditorp(spe.dhel.nmds, display="species",col="black",air=0.3, font=1, 
         pch="+")
legend("topleft", c("species", "sites"), ncol=3, pch=c("+", 19),
       pt.bg=c("black"),
       col="black", cex=0.9, bty="n", xpd=T, inset=c(0, -0.12))

# Para colocar as linhas dos eixos no ponto central
# Calculando a média das coordenadas x e y dos pontos
media_x <- mean(spe.dhel.nmds$points[, 1])
media_y <- mean(spe.dhel.nmds$points[, 2])

# Adicione as linhas para indicar o ponto central
abline(v = media_x, col = "gray")  # Linha vertical na média de x
abline(h = media_y, col = "gray") # Linha horizontal na média de y

view(species)


# A nMDS mostra talvez um exemplo mais claro do que está acontecendo no campo 
#Nesse caso, todos os tratamentos foram muito similares em termos de composição (elipses sobrepostas)
#o que indica que por agora nenhum deles mostra um efeito de prioridade muito claro.  

#Se bem esses resultados não eram dos mais esperados, são interessantes do ponto de vista 
#ecológico e sobretudo como técnica de restauração. Por exemplo, em campo vimos muitas espécies 
#que não formavam parte do grupo das semeadas, o que indica que existem espécies que talvez estão 
#mais adaptadas ao distúrbio e começam a cobrir o solo de forma rápida, como as cyperáceas e a 
#gramínea Deschampsia caespitosa, que ocorreram em quase todos os tratamentos. Em contraste, as espécies
#semeadas ocorreram bem menos. Fatores bióticos como dormência e herbivoria, podem estar associadas. 
#As sementes com dormência ao estar mais tempo expostas podem sofrer de herbivoria por formigas, por exemplo,
#levando as sementes que se encontram no solo..
#São muitas possibilidades, e acho que vale a pena conversar sobre que caminho iriamos seguir a partir 
#destes primeiros resultados. 