# M193–S37 · prova e reprodução

## 1. Escopo da auditoria

O ponto de partida é o commit `768b7a70fba1c45d3570958719f60f155a8e2054`.
O lançador verifica o manifesto e os arquivos da M192R1 antes de importar
o lançador anterior. Segue a cadeia M192, M160, M104, M53, M45 e M31 até
os arquivos S37 a S44 utilizados. Não se usa uma hipótese sobre zeros.

A [auditoria analítica](AUDIT.md) reconstrói a minoração em todo o domínio
de forma, inclusive os graus 384 e 385, e dá uma segunda prova diádica
para os pisos da M192R1. A [ponte geométrica](BRIDGE.md) trata dos 1050
modos, dos momentos e da comparação com S30. Ambas distinguem a conclusão
física dos enunciados históricos.

Aqui damos outra certificação matricial. A montagem física, os momentos,
as integrais por bandas, a base de Legendre e as rotinas de aritmética
Arb são compartilhados com M192R1. A avaliação do minorante, a eliminação
dos parâmetros auxiliares e o teste final de positividade têm outra
implementação. Ao repetir S37, exigimos a identidade dos dados da cabeça
e da contabilidade antes do novo teste. Em outra via recalculamos o teto
espacial. A independência não se estende à biblioteca numérica ou a todos
os lemas de montagem.

## 2. Prova sem uma inversa certificada da métrica de testes

Conservamos a notação da [M192R1](../NUMERIA_V186_M192R1/PROOF.md).
Para a cabeça de 193 modos escrevemos $x$ e para a cauda $z=(u,d,o)$,
com $u$ na faixa baixa, $d$ nas duas bandas altas e $o$ no exterior.
Sejam $v=(x,u)$ e $a=(t,w)$ os coeficientes dos testes logarítmicos
e de translação. Nesta seção $a$ é apenas a variável de teste.
A minoração variacional das duas formas positivas, completando quadrados
em $d,o$, fornece **para quaisquer** $t,w$

$$
W[E_{193}x+z] \ge s\|z\|^2+
v^*\begin{pmatrix}H&V_l^*\\V_l&W_l\end{pmatrix}v+
2\Re\langle u,[T_{S,l},Z_l]a\rangle
-(x,t,w)^*G(x,t,w).
$$

A matriz de custo $G$ é a soma das seguintes formas.

* Os dois Grams das bandas, na ordem $(x,t,w)$, com a inversa por
  LDL de cada banda de sexta ordem.
* $e\|x\|^2+t^*S_Ft+w^*Cw$.
* $\beta(x,t)^*L(x,t)$, com o Gram exterior logarítmico conjunto.
* $\alpha(x^*A_o x-2\Re(w^*K_o x)+w^*Ew)$, o quadrado exterior
  de translações.

Aqui $s=2^{-30}$, $e=(\epsilon+\rho)^2/s$, $y=1/128$,
$\alpha=(1+y)/f$ e $\beta=(1+1/y)/f$. O custo exterior usa o
mesmo $f$ uma única vez via Young. Na caixa de cauda, $2s$ já foi
retirado da diagonal. Um $s$ financia o erro misto e o outro fica
explícito. Nenhum termo do custo da S30 ou de uma dimensão anterior
se acumula com esses débitos.

Escolhemos uma aplicação linear **pontual diádica** $a=Bv$. A solução
central de um sistema linear com o bloco auxiliar de $G$ é apenas uma
proposta. Defina $P_xv=x$, $P_uv=u$ e $Dv=(P_xv,Bv)$. Avaliamos
diretamente, com as bolas de $G$ e os coeficientes exatos de $B$,

$$
N_B=\begin{pmatrix}H&V_l^*\\V_l&W_l\end{pmatrix}
+P_u^*[T_{S,l},Z_l]B+B^*[T_{S,l},Z_l]^*P_u-D^*GD.
$$

Não há hipótese sobre a precisão da solução central. Um teste ruim
pode perder positividade e a desigualdade continua válida. O campo
`central_defect_max` é diagnóstico. O hash em `proposal.digest` vincula
a matriz de testes regenerada. A etapa de prova não chama a otimização
nem o diagnóstico de Schur da M192R1.

## 3. Teste global por resíduo de Gram

Para um candidato $\delta>0$ calculamos uma Cholesky aproximada do
ponto médio de $N_B-2\delta I$ na ordem inversa das coordenadas, em
blocos de até 24. Tomam-se pontos diádicos, inclusive nas atualizações
de Schur. Desfazendo a permutação nas linhas do fator obtém-se $D_0$.
A etapa decisiva em 1536 bits forma a matriz residual inteira, incluindo
as entradas acima e abaixo da diagonal, contra os intervalos originais

$$
E=N_B-D_0D_0^*-2\delta I,\qquad
\eta=\max_i\sum_j\sup|E_{ij}|.
$$

A matriz exata é simétrica. Logo $\|E\|_2\le\eta$.
Se $\eta<\delta$, então $N_B\succeq\delta I$, mesmo sem
informação sobre a qualidade do fator proposto. Consequentemente

$$
W[E_{193}x+z]\ge s\|z\|^2+\delta(\|x\|^2+\|u\|^2)
\ge\min(s,\delta)(\|x\|^2+\|z\|^2).
$$

Isso abrange inclusive vetores com $x=u=0$. Os hashes dos dois fatores
usam a dimensão em decimal, depois mantissa e expoente binário em
hexadecimal com sinal quando negativo, na ordem das linhas.
Aritmética intervalar, resíduos e pisos são regenerados a partir dos
insumos, sem ler os fatores de uma execução prévia.

Se a proposta encontra um pivô não positivo, tentamos construir um
vetor de coordenadas inteiras fixando o modo atual em $2^{384}$ e
resolvendo nas coordenadas já percorridas. Um resultado negativo exige
que o extremo superior do quociente de Rayleigh, reavaliado em $N_B$
sem deslocamento, seja negativo. Esse resultado só obstrui o minorante
escolhido. Uma falha de pivô sozinha não estabelece o sinal.

## 4. Suporte aritmético e teto espacial

Retomamos $a$ para a semilargura. Testamos a largura racional S37,
$8/5$ e $161/100$. A ordem é

$$
\log23<2a_{37}<16/5<\log25<322/100<\log27.
$$

Duas rotinas independentes confrontam a lista de potências primas
ativas, uma por enumeração até 26 e outra por lista explícita. Todas
as comparações críticas usam Arb com pelo menos 512 bits. A potência
$25=5^2$ contribui com peso $\log 5/5$ em cada sentido, ativo só
quando $2a>\log25$. Na igualdade o contato tem medida zero. Cada
potência ativa entra no cálculo completo dos momentos de contato, nos
dois Grams espaciais, nas colunas de teste e nas linhas de translação.
As 26 ou 28 translações assinadas dividem o suporte em 27 ou 29 peças.

Como controle direto, escreva $y=\log(q)/a$, $h=2-y$ quando ativo.
Para o primeiro polinômio de cada paridade, a entrada assinada de
$-\mathcal A$ dessa potência é seu peso multiplicado por $-h$ no par
e por $-(h^3-3hy^2)/4$ no ímpar. A segunda identidade vem de
$3\int_{y-1}^1 t(t-y)\,dt$. Para um contato inativo a entrada é zero.
Esses valores são sondas. Não se somam às matrizes calculadas.

Em uma grade de $N$ células uniformes, seja $v_i>0$ inteiro, zero
fora da grade. Para um salto assinado $d$, certifica-se
$k=\lfloor Nd/(2a)\rfloor$ e o limiar $k+1-Nd/(2a)$ em $(0,1)$.
O alvo da translação a partir da célula $i$ passa de $i+k$ a $i+k+1$.
A ordem de todos os limiares é estrita. Substituindo cada peso pela
cota inteira superior em unidades de $2^{-48}$, calculamos $r_i$,
o máximo da soma ponderada sobre os intervalos delimitados pelos
limiares comuns. A simetria e o teste de Schur ponderado dão

$$
\|\mathcal A\|\le c_0=\max_i\frac{r_i}{2^{48}v_i}.
$$

Para S37 reproduzimos os pesos de 131072 células a partir de 4096
pesos históricos, conferindo tanto o hash quanto a razão máxima.
Para as novas larguras iniciamos com pesos constantes e refinamos
sucessivamente em 4096, 16384, 65536 e 262144 células. As iterações
somam o peso da própria célula, normalizam e arredondam em uma grade
inteira. Usar reflexão nas propostas não é premissa da prova.
O teto final é recalculado em **todas** as células com inteiros,
incluindo ambas as extremidades da janela.

## 5. Cortes e extensão por inclusão

Na largura inicial conservamos o corte 600, os 864 testes de translação,
os 96 testes do resto logarítmico e o último painel até 242. Nas duas
larguras seguintes, a diagonal disponível no início da banda alta
em 600 fica negativa. O novo corte é 768, com 1024 testes de translação
e 128 logarítmicos. Os demais cortes são 3000 e 6000. A faixa baixa
continua a começar em 193 e contém integralmente os índices deslocados.
Em cada paridade são recalculadas 210 entradas de fronteira e verificadas
por primitivas simples. A desigualdade $239a<386+p$ permite usar
painéis com extremos 1, 100, 170, 206, 230 e 239. O contorno de Taylor
de S44 satisfaz $3a/2<\pi$ nas três geometrias.

Se $a'\le a$, a extensão por zero de $[-a',a']$ em $[-a,a]$
é uma isometria em cada paridade, preserva a transformada, o domínio
logarítmico, o polo e a autocorrelação. Para $\log q\ge2a'$ o par
de translações tem produto quadrático nulo no vetor estendido, ainda
que ativo na janela maior. Portanto qualquer piso provado em uma
semilargura maior vale em todas as menores, inclusive através do
limiar de 25. Essa transferência é unidirecional. Não supomos
continuidade em norma do operador de translação nem extrapolamos
um piso para uma largura maior.

## 6. Recuperação das potências inversas na faixa baixa

Nas larguras novas primeiro testamos o mesmo tipo de perda uniforme de
M192R1. Quando encontramos uma direção negativa, registramos o vetor
inteiro e aplicamos uma segunda desigualdade. Escreva $J=193$, $n_0=2J+p$
e seja $M_k$ a compressão do multiplicador $t^{-2k}$ à cauda, via a
isometria $K_p$. Pela [auditoria](AUDIT.md), $M_k$ tem forma
$\|I^kz\|^2$, com $I$ a primitiva, e

$$
0\preceq M_k\preceq b^{(k)}I_{\rm id},\qquad
b^{(k)}=\prod_{j=0}^{k-1} b_{n_0-j}.
$$

Aqui $I_{\rm id}$ é a identidade. Os vinte coeficientes $c_k$ são
negativos, verificados racionalmente. Antes de arredondar a perda
uniforme para cima, a margem positiva descartada era

$$
P=\sum_{k=1}^{20}(-c_k)(b^{(k)}I_{\rm id}-M_k)\succeq0.
$$

A desigualdade continua válida após o arredondamento exterior.
No cálculo de $P$ não se inclui o erro $\epsilon$ da digama.
Seja $B$ a projeção sobre os índices $[193,748)$. Aplicar $P$ a
$z-Bz$ mostra que

$$
P[z]\ge 2\Re\langle z,PBz\rangle-P[Bz].
$$

Cada coluna de $M_k$ coincide na cauda com a projeção de
$(-1)^k I^{2k}$ por Plancherel ou por integração por partes. Cada uma
das $2k$ primitivas troca a paridade e desloca o grau em uma unidade.
Os termos de borda se anulam por ortogonalidade. A semilargura em índices
da mesma paridade é, portanto, $k$. Segue que $PB$ tem imagem abaixo de
768. A matriz de correção guarda o bloco quadrado e todos os cruzados
com os últimos 20 índices da faixa baixa. O bloco desses 20 entre si
fica nulo. Essa correção variacional pode ter direções negativas, porém
é sempre menor ou igual a $P$. Todas as potências são calculadas sem
projeções intermediárias, com a recorrência da primitiva em base
ortonormal. Um teste separado compara os cruzados com a recorrência
racional de S44. Nenhum termo envolve o cruzado com a cabeça exata.

No primeiro refinamento reduzimos a reserva para $s'=2^{-54}$. No bloco de cabeça
debitamos apenas o incremento
$(\epsilon+\rho)^2(1/s'-1/s)$ e devolvemos $2(s-s')$ nas diagonais
baixas. Nas bandas altas e no exterior, retemos os pisos mais fracos
já usados, pois o novo orçamento permite aumentar essas diagonais.
O mapa de testes fica fixo. A minoração resultante vale com
$s'\|z\|^2$ explícito. Os deslocamentos testados são inferiores a $s'$.

As parcelas na direção antiga são diagnósticos. Refazemos o teste
de Gram em todas as coordenadas. Se ainda houver testemunha negativa
no índice $j$, aplicamos a mesma verificação por resíduo à restrição
$[j+1,768)$, mantendo o restante da cauda. Esse teste certifica somente
o subespaço com as coordenadas $0,\ldots,j$ nulas.

## 7. Escolha da reserva após o contato de 25

Na paridade par, em $a=161/100$, o primeiro refinamento com
$s_1=2^{-54}$ ainda dá uma direção negativa de índice zero.
O teste de Gram na restrição $[1,768)$ certifica os outros índices
com a cauda. Em particular esse minorante tem exatamente um
autovalor negativo, por interlação. Os dois cálculos estão preservados
em `first_refinement`.

Para o vetor dessa obstrução normalizado em $(x,u)$, ponha
$h=\|x\|^2$, $1-h=\|u\|^2$, $D=(\epsilon+\rho)^2$.
Mantendo os pisos nas bandas altas e no exterior, a parte variável
do custo na reserva $t$ fica

$$
C(t)=Dh/t+2t(1-h).
$$

Pois devolvemos $2(s-t)$ no bloco baixo e substituímos $D/s$ por
$D/t$ na cabeça. Como $0<h<1$, o custo é estritamente convexo e o
mínimo ocorre em $\sqrt{Dh/(2(1-h))}$. Essa fórmula apenas orienta
a escolha diádica $s_2=2^{-45}$. Na segunda tentativa partimos da
matriz original com $s=2^{-30}$ e **substituímos** a primeira
correção pelo cálculo com $s_2$. O termo das potências inversas
permanece idêntico. As reservas em bandas altas e no exterior continuam
válidas porque ambos os valores são menores que $s$.

O ganho sobre a testemunha da primeira tentativa é exatamente

$$
C(s_1)-C(s_2)
=Dh(2^{54}-2^{45})-2(1-h)(2^{-45}-2^{-54}).
$$

O verificador recalcula o ganho como fração a partir do vetor inteiro
e das cotas diádicas. O produtor mede novamente o quociente por Arb
em todas as entradas. O teste de sinal da matriz inteira usa a
fatoração com resíduo da seção 3, independente da melhoria observada
nessa direção.

## 8. Conclusão e margens do teste matricial

As cotas de $\eta$ abaixo são superiores e arredondadas para fora.
Em todas as linhas $\eta<\delta_p$ e a reserva explícita é maior
que $\delta_p$. O primeiro índice físico é sempre zero.

| $a$ | Paridade | Ordem de $N_B$ com a correção aplicável | Reserva explícita | $\eta$ no máximo | $\delta_p$ |
|---|---|---:|---:|---:|---:|
| $a_{37}$ | par | 600 | $2^{-30}$ | $4{,}690\cdot 10^{-198}$ | $2^{-376}$ |
| $a_{37}$ | ímpar | 600 | $2^{-30}$ | $4{,}701\cdot 10^{-198}$ | $2^{-364}$ |
| $8/5$ | par | 768 | $2^{-54}$ | $2{,}757\cdot 10^{-196}$ | $2^{-416}$ |
| $8/5$ | ímpar | 768 | $2^{-54}$ | $2{,}764\cdot 10^{-196}$ | $2^{-404}$ |
| $161/100$ | par | 768 | $2^{-45}$ | $3{,}484\cdot 10^{-196}$ | $2^{-432}$ |
| $161/100$ | ímpar | 768 | $2^{-54}$ | $3{,}460\cdot 10^{-196}$ | $2^{-420}$ |

Para $0<a\le161/100$, por inclusão e soma ortogonal das paridades,
a forma física da seção 1 da [auditoria](AUDIT.md), com a lista
de potências primas determinada pelo suporte de cada intervalo,
satisfaz $W[f]\ge 2^{-432}\|f\|^2$. Em $a\le8/5$ e em $a\le a_{37}$
podem-se usar respectivamente os pisos comuns mais fortes $2^{-416}$
e $2^{-376}$. Essa dedução é local em largura e independe da ponte
com a matriz histórica S30.
