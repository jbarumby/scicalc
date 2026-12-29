# M194 · Positividade física e contato de 27

## 1. Forma, espaço e alcance

Partimos da [M193](../NUMERIA_V186_M193/PROOF.md) no commit
`8a638519100e763f702c88378b430271f59c7ea6`.
Para $a=81/50$ ou $33/20$, em $[-a,a]$, estenda $f$ por zero e use
$\widehat f(t)=\int f(x)e^{itx}\,dx$. O domínio é o de energia
$\int \log(2+|t|)|\widehat f(t)|^2dt<\infty$ em $L^2$. Escrevemos

$$
\begin{aligned}
W_a[f] &= \int_{\mathbb R}\big(\Re\psi(1/4+it/2)-\log\pi\big)
                 |\widehat f(t)|^2\frac{dt}{2\pi}
             -\langle f,\mathcal A f\rangle + \mathcal P[f],\\
(\mathcal A f)(x)&=\sum_{q=r^j,\ \log q<2a}
 \frac{\log r}{\sqrt q}\big(f(x+\log q)+f(x-\log q)\big),\\
\mathcal P[f]&=\int_{-a}^a\int_{-a}^a
 2\cosh((x-y)/2)\overline{f(x)}f(y)\,dy\,dx .
\end{aligned}
$$

Aqui $r$ é primo e $j\ge1$. As paridades são ortogonais para a forma
por reflexão. Na paridade $p=0,1$ o polo é
$2(-1)^p|\langle e^{x/2},f\rangle|^2$. A base ortonormal é
$\sqrt{(2m+1)/(2a)}P_m(x/a)$, $m=2i+p$, onde $i$ é o índice em cada
paridade. Os argumentos de domínio, compressão do logaritmo e
passagem ao infinito da [auditoria M193](../NUMERIA_V186_M193/AUDIT.md)
aplicam-se com os cortes abaixo. A representação da energia por saltos
está em [SYMBOL](SYMBOL.md), §1.

A extensão por zero de uma janela centrada menor conserva a norma, a
transformada e o polo. A autocorrelação é nula para todo deslocamento de
módulo maior ou igual ao comprimento do suporte. Assim, demonstrado um
piso para a janela inteira numa semilargura, ele vale nas menores,
inclusive nas igualdades de contato. Uma **restrição de índices** de
Legendre não desfruta dessa regra em geral. Nenhuma identificação com
a matriz histórica S30 é utilizada.

## 2. Cruzamento e montagem

As comparações dirigidas dão
$$
\log25<81/25<\log27<33/10<\log29,\qquad
1{,}6479184330021645<\tfrac12\log27<1{,}6479184330021646.
$$
O programa confere a lista explícita por enumeração independente das
potências. O peso de 27 é $\log3/\sqrt{27}$ em cada sentido. Em
$a=1{,}62$ o contato é vazio. Em $a=1{,}65$ seu comprimento é
$3{,}30-\log27\simeq0{,}004163133996$. Ponha $y=\log27/a$,
$w=\log3/\sqrt{27}$ e $l=(2-y)_+$. As contribuições a $-\mathcal A$
no primeiro elemento diagonal são $-wl$ no par e
$wl(3y^2-l^2)/4$ no ímpar por integração de $1$ e $3x(x-y)$
na variável normalizada. Em $1{,}65$ dão aproximadamente
$-0{,}00053345651$ e $+0{,}00159633331$.
São controles independentes. As translações já entram por inteiro
na montagem da cabeça, nas linhas cruzadas e nos Grams.

| $a$ | Cabeça $H$ | Corte $n$ | Saltos assinados | Peças | Termos de momentos | Bits da cabeça |
|---|---:|---:|---:|---:|---:|---:|
| $81/50$ | 224 | 864 | 28 | 29 | 4768 | 2816 |
| $33/20$ | 256 | 1088 | 30 | 31 | 5312 | 3136 |

A cabeça $[0,H)$ é a compressão física completa. O cálculo de S44
usa $3a/2<\pi$, com o resto dirigido. O Gram espacial usa quadratura
de Gauss de ordem $2H-1+p$ em cada peça, exata até o grau
$4(H-1)+2p$ exigido. Há também um Gram ampliado, com $H$ substituído
por $H+R$, onde $R$ é o número de testes de translação. A montagem
compara as entradas comuns com as integrais de contato e com a
recorrência de translação. Para o teto de Schur de
[cap27.py](cap27.py) aplica-se o §4 da prova M193. As ordens de todos
os saltos, inclusive os de 27 se ativos, são separadas a 512 bits.
O máximo final é tomado por varredura inteira **em todas** as 262144
células, com pesos positivos e coeficientes majorados em unidades de
$2^{-48}$. Resulta $\|\mathcal A\|\le c_0$, com os racionais exatos
nos certificados. Apresentamos limites arredondados para fora.

| $a$ | $c_0$ menor que | Piso na primeira banda alta maior que | Piso exterior maior que |
|---|---:|---:|---:|
| $81/50$ | 5,031740 | 0,10296 | 2,04066 |
| $33/20$ | 5,225155 | 0,12166 | 1,82889 |

## 3. Resto da digama por 66 primitivas

Usamos a expansão da [M192R1](../NUMERIA_V186_M192R1/PROOF.md),
seção de auditoria de Binet. A expansão usada **na matriz** termina
na potência $t^{-40}$. Para o erro fazemos uma expansão finita mais
longa. Com $z=1/4+it/2$, $K=32$ e $I_j=|B_{2j}|/(4j)$, escreva
$$
\Re\psi(z)-\log(t/2)=\sum_{j=1}^K c_j t^{-2j}+R_K(t),\qquad
c_j=\frac{(-1)^{j+1}4^j}{2j}B_{2j}(1/4).
$$
Para **todo** $t>0$, $|R_K(t)|\le C_K t^{-2K-2}$, onde
$$
\begin{aligned}
C_K={}&\frac{1/(2K+2)+2}{4^{K+1}}
  +\sum_{i=1}^K 2\cdot4^i I_i
                 \binom{2K+1}{2i-1}4^{i-K-1}\\
  &+2\cdot4^K\big[(4+4\lambda) I_{K+1}+4I_{K+2}/\lambda\big],
 \qquad\lambda=(K+1)/3 .
\end{aligned}
$$
A extensão abaixo de $t=1$ requer justificativa. Para $x=1/(4t^2)$
o módulo do resto de ordem $K$ de $\log(1+x)$ é
$\int_0^x v^K/(1+v)\,dv\le x^{K+1}/(K+1)$. O do termo
$-2x/(1+x)$ é $2x^{K+1}/(1+x)$. O Taylor deslocado de
$(1-\mathrm i w)^{-2j}$, com $w=1/(2t)$, usa $|1-\mathrm i w|\ge1$ para
todo $w$ real. Finalmente
$t^2/|z^2+u^2|\le4+8u\le4+4\lambda+4u^2/\lambda$
resulta da minimização em $(t/2)^{-2}\ge0$ na prova citada.
A expansão geométrica **finita** da integral de Binet e
$|z|\ge t/2$ dão a última parcela. Os $I_j$ são momentos na reta
positiva. Verificamos os 34 valores por Bernoulli racional, pela
série de Euler da eta com resto e por gama e zeta em Arb.
A recorrência racional independente recompõe cada $c_j<0$ e $C_K$.

Para $m_0=2H+p$ ponha
$$
 b_m=\frac{4a^2}{(2m-1)(2m+3)},\qquad
 P_i=\sqrt{\prod_{\ell=0}^{i-1}b_{m_0-\ell}}.
$$
A primitiva de extremo esquerdo nulo em grau $m$ tem dois coeficientes
em graus $m\pm1$, de módulos $a/\sqrt{(2m+1)(2m+1\pm2)}$.
O dobro da soma dos quadrados é $b_m$. Cada aplicação reduz o grau
mínimo em no máximo um e intercambia as paridades. Por Cauchy–Schwarz
nas duas contribuições a cada linha, a norma da primitiva em graus
$\ge m$ é no máximo $\sqrt{b_m}$. Como $m_0\ge448$, antes de cada
uma das 66 integrações a média é zero e a primitiva também se anula
no extremo direito. Assim o prolongamento por zero não cria termos
de fronteira na derivada. Por Plancherel, para a isometria de paridade
$\mathcal K_p$ e toda a cauda $z_0\in Q_H$,
$$
 \|t^{-i}\mathcal K_p z_0\|_2\le P_i\|z_0\|_2,\qquad 1\le i\le66 .
$$
Isto vale primeiro para polinômios e depois por continuidade e
fechamento do multiplicador. Pela desigualdade triangular,
$$
 \|R_{20}\mathcal K_p z_0\|_2\le \epsilon\|z_0\|_2,\qquad
 \epsilon=\sum_{j=21}^{32}|c_j| P_{2j}+C_{32}P_{66}.
$$

| $a$ | $\epsilon$ par menor que | $\epsilon$ ímpar menor que |
|---|---:|---:|
| $81/50$ | $3{,}878\cdot10^{-86}$ | $3{,}516\cdot10^{-86}$ |
| $33/20$ | $2{,}397\cdot10^{-88}$ | $2{,}201\cdot10^{-88}$ |

O método anterior por painéis é reavaliado para comparação até
275 ou 309, respectivamente, com $275(81/50)<448$ e
$309(33/20)<512$. A nova cota é menor que um trilionésimo da anterior
em cada setor. Só a nova entra na minoração.

## 4. Contabilidade da matriz reduzida

Escreva $x$ na cabeça e $z_0=(u,d,o)$ na cauda. As faixas são
$[H,n)$, $[n,3000)\cup[3000,6000)$ e $[6000,\infty)$, respectivamente.
A primeira começa exatamente onde termina a cabeça. As três faixas
finitas mantêm a ordem 6 do resolvente da M192R1, §3. As ligações entre
faixas são retiradas como quadrados positivos **antes** de expandir.
Se $Z_6$ é a correção, $D=\operatorname{diag}(b_{2i+p})$ na cauda e
$\Lambda$ o operador logarítmico de símbolo $\log(t/(2\pi))$, sobram
duas formas positivas distintas,
$$
 R_0=c_0I-\mathcal A,\qquad
 S=\Lambda_{QQ}+\tfrac12\log D+\log(2\pi)I-Z_6 .
$$
Usamos as colunas de testes $U$ nos primeiros $R$ índices da cauda
e $F$ nos primeiros $k$. Pela positividade de $R_0[z_0-Uw]$ e
$S[z_0-Ft]$, cada forma admite sua minoração tangente para quaisquer
$w,t$. Os dois testes podem usar graus comuns. O cruzado físico com a
cabeça contém $\Lambda_{QH}-\mathcal A_{QH}$ e a correção das vinte
potências de Binet calculadas antes de projetar. O controle independente
confere os 210 pares $i=H+j$, $i'=H-1-l$, $j,l\ge0$, $j+l<20$,
inclusive o sinal. As ordens 21 a 32 pertencem só ao controle de erro.

A perda uniforme nas potências é
$\tau=\epsilon+\sum_{j=1}^{20}|c_j|P_j^2$.
Ela cobre a cauda contra si própria. A norma do cruzado omitido é
limitada por $\epsilon+\rho$, onde $\rho$ controla o polo cruzado.
As perdas do polo na cauda são zero no par e o resto positivo de
Taylor em módulo no ímpar, como na M192R1. Com $s=2^{-30}$, reserve
$2s$ na diagonal da cauda e cobre na cabeça $(\epsilon+\rho)^2/s$.
Um $s$ é usado por Young e o segundo fica disponível. A diagonal
remanescente é
$$
 -\tfrac12\log b_{2i+p}-\log(2\pi)-c_0-\pi_H-\tau-2s ,
$$
com $\pi_H$ a perda do polo. O termo $Z_6$ é somado nas faixas finitas.
Cada uma das duas bandas altas é eliminada separadamente por LDL
dirigida. No exterior a diagonal é minorada pelo piso $f$ no índice
6000. Há um único custo de Young com $y=1/128$ para o exterior,
com coeficientes $(1+y)/f$ no Gram das translações e $(1+1/y)/f$
no Gram logarítmico conjunto de cabeça e testes. Este tem ordem angular
20 e parâmetro interno $1/64$. A parte espacial usa Parseval antes
de combinar as linhas com $\Lambda$.

Em $v=(x,u)$ aplica-se a construção de
[M193, §2](../NUMERIA_V186_M193/PROOF.md) com estes blocos.
A solução central apenas propõe $(t,w)=Bv$. A substituição do mapa
diádico $B$ no custo conjunto original é dirigida. Assim obtemos uma
matriz $N_B$ de ordem $n$ sem supor a qualidade dessa solução.

Fazemos duas correções da M193, §§6–7. Primeiro a margem positiva
das potências
$$
 P=\sum_{j=1}^{20}|c_j|(P_j^2 I-M_j),\qquad
 M_j[z_0]=\|I_{\rm prim}^{\,j}z_0\|^2
$$
é recuperada pela desigualdade
$P[z_0]\ge2\Re\langle z_0,PB_0 z_0\rangle-P[B_0 z_0]$,
onde $B_0$ projeta em $[H,n-20)$. O suporte das colunas de $PB_0$
termina antes de $n$ porque cada potência acopla no máximo 20 índices
de paridade. Segundo, mantenha a diagonal nas bandas altas e no exterior
e troque a reserva explícita por $s'=2^{-49}$. Devolva
$2(s-s')I$ somente na faixa baixa e desconte na cabeça somente
$(\epsilon+\rho)^2(1/s'-1/s)I$. A folga adicional nas bandas altas
é descartada. Com $N$ a matriz corrigida, fica
$$
 W_a[f]\ge N[v]+s'\|z_0\|^2.
$$
O valor de $\epsilon$ arredondado para cima torna a correção
conservadora. Não se acumula custo de um ensaio anterior.

## 5. Teste final e interpretação de uma falha

Os setores usam 1536 bits para as linhas de contato, 768 na montagem
reduzida, 2560 no Gram angular e 1536 na correção e no teste final.
A Cholesky em ordem inversa, em blocos de até 24, propõe um fator
diádico $L_0$ com as linhas de volta à ordem original. Para
$\delta_p$ indicado no registro, calculamos nas bolas originais
$$
 \eta=\max_i\sum_j\sup|(N-L_0L_0^*-2\delta_p I)_{ij}|.
$$
Por simetria, se $\eta<\delta_p<s'$,
$N\succeq\delta_p I$ e $W_a[f]\ge\delta_p\|f\|^2$. Isto cobre
inclusive $x=u=0$. Se a proposta falhar no índice $i$, um vetor
inteiro com entrada $2^{384}$ nesse índice só é aceito como
obstrução quando o **extremo superior** de $N[v]/\|v\|^2$ é
negativo, sem deslocamento. Novo teste de Gram sobre $[i+1,n)$
certifica então o subespaço que anula os índices $0,\ldots,i$,
mantendo todas as bandas e o exterior. O sinal negativo do minorante
não dá um sinal negativo da forma física.

| $a$ | $R$ | $k$ | Bits de projeção | $\delta_0$ | $\delta_1$ |
|---|---:|---:|---:|---:|---:|
| $81/50$ | 1024 | 144 | 4096 | $2^{-448}$ | $2^{-436}$ |
| $33/20$ | 1088 | 160 | 4096 | $2^{-484}$ | $2^{-472}$ |
| $33/20$ | 1088 | 320 | 4096 | $2^{-484}$ | $2^{-472}$ |
| $33/20$ | 1536 | 384 | 5120 | $2^{-484}$ | $2^{-472}$ |

Esses são deslocamentos de teste. O alcance efetivo de cada linha
depende da verificação no espaço inteiro ou na restrição indicada
pelo próprio certificado. Em $81/50$ temos $\eta<1{,}828\cdot10^{-195}$
em ambas as paridades no espaço inteiro. Em $33/20$, com 160 testes
logarítmicos, os primeiros índices de obstrução em ordem inversa
são 16 e 18, correspondentes aos graus 32 e 37. Os resíduos nas
restrições são menores que $1{,}116\cdot10^{-194}$.

## 6. Fechamento em 1,65 e alcance analítico

Com $k=320$, $R=1088$ os índices de obstrução ainda são 15 e 17.
Os índices iniciais das restrições positivas passam a 16 e 18.
A [auditoria dos vetores](LOGLOSS.md) mede o ganho em $S$ isolado
e o sinal físico dos dois polinômios da tentativa com $k=160$.
Nenhum ganho escalar dessa auditoria é creditado à matriz final.

Com $k=384$ e $R=1536$ as duas matrizes de ordem 1088 passam
**a partir de zero**, cada uma em 46 blocos de Cholesky, com
$$
 \eta_0<2{,}496\cdot10^{-189}<2^{-484},\qquad
 \eta_1<2{,}499\cdot10^{-189}<2^{-472}.
$$
Os arquivos [wide-0](wide-0.json) e [wide-1](wide-1.json)
contêm os extremos diádicos do resíduo, os blocos, os débitos e os
hashes dos mapas e fatores reconstruídos. A tentativa final altera
dois espaços de teste e a precisão de projeção. Não atribuímos
todo o ganho à alteração de apenas um deles.

Pelos §§1 e 5, inclusive nos setores com cabeça e faixa baixa
simultaneamente nulas,
$$
 W_a[f]\ge
 \begin{cases}
 2^{-448}\|f\|^2,&0<a\le81/50,\\
 2^{-484}\|f\|^2,&81/50<a\le33/20 .
 \end{cases}
$$

Pela [extensão por semigrupo](SEMIGROUP.md), com $S=484$ e
$L=33/10$, também vale $W_a[f]\ge2^{-485}\|f\|^2$ para
$0<a\le33/20+2^{-587}$. O passo atua sobre a janela inteira, sem
extrapolar os testes de uma única paridade. A estimativa uniforme de
[SYMBOL, §6](SYMBOL.md) e a taxa nula de [EXTENSION, §4](EXTENSION.md)
continuam sem demonstração. Os resultados sobre dois retângulos e
os momentos em larguras maiores não ampliam o enunciado acima.
