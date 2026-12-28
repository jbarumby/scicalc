# Auditoria da positividade da forma S37 na M192R1

**Parecer.** Na semilargura racional da M192R1, os pisos por paridade
são $2^{-376}$ no par e $2^{-364}$ no ímpar. O piso comum $2^{-376}$
vale para toda a janela no domínio da forma. A passagem do certificado
finito à afirmação infinita usa uma reserva estritamente positiva em
toda a cauda. Nenhuma hipótese sobre a localização dos zeros é necessária.

A referência auditada é o diretório [M192R1](../NUMERIA_V186_M192R1)
do commit `768b7a70fba1c45d3570958719f60f155a8e2054`. O SHA-256 de
seu manifesto é
`51b9f3146b46041ce9aa18e154a4b96b02aa4a591ed11f72e16d30853c25dcae`.
Os dois certificados têm a mesma semilargura $a$, o racional exato de
`M192R1.head.width`. Nesta auditoria reconstruímos o argumento por
desigualdades de formas e por uma segunda estimativa do piso que dispensa
estimar a norma de uma coluna da inversa. As cotas numéricas usam os
extremos diádicos dos registros e dependem da montagem intervalar
autenticada. A leitura dos JSON, por si só, não verifica as matrizes.

## 1. Espaço e partição exaustiva

Em $I=[-a,a]$ sejam $H_p$ os subespaços de paridade $p=0,1$ de
$L^2(I)$ e $K_p$ a transformada de cosseno ou seno com fator
$1/\sqrt{\pi}$ em $t>0$. A extensão por zero, Plancherel e a reflexão
dão $\|K_p f\|=\|f\|$. O produto interno é antilinear na primeira entrada.
Na notação da [S37](../NUMERIA_V186S37/replay/NUMERIA_V186S37/PROOF.md),

$$
W_p[f]=\int_0^\infty \alpha(t)|K_pf(t)|^2\,dt
       -\langle f,\mathcal A f\rangle+2(-1)^p|\langle e^{x/2},f\rangle|^2,
\qquad
\alpha(t)=\Re\psi(1/4+it/2)-\log\pi.
$$

A contribuição polar tem esse sinal porque a reflexão troca as
avaliações em $\pm i/2$ com fator $(-1)^p$. As duas translações
comprimidas de deslocamento absoluto $\log q$ entram em $\mathcal A$ com peso
$\log(r)/\sqrt q$ para $q=r^j$, $r$ primo e $j\ge1$.
Uma verificação com Arb a 512 bits na largura racional dá
$5\cdot10^{-77}<2a-\log23<5{,}01\cdot10^{-77}$ e
$\log25-2a>0{,}083$. O suporte tem exatamente treze potências
primas, incluindo 23. A semilargura arredondada em precisão dupla
não resolve esse contato.

O domínio é $\mathcal D_p=\{f\in H_p:\sqrt{\log(2+t)}K_pf\in L^2\}$.
A norma de gráfico ponderada é completa porque $K_p$ é uma isometria
e o multiplicador é fechado. A diferença $\alpha(t)-\log(2+t)$ é
limitada pela regularidade na origem e a assíntota da digama no infinito.
O polo e $\mathcal A$ são limitados. Isso dá uma forma fechada e
semilimitada, densa pois contém os polinômios. Cada polinômio estendido
por zero tem transformada $O((1+t)^{-1})$ por integração por partes,
logo pertence inclusive ao domínio do operador associado.

Escreva $e_n=\sqrt{(2n+1)/(2a)}P_n(x/a)$, $n=2j+p$. A completude
dos polinômios de Legendre e a reflexão decompõem qualquer
$f\in\mathcal D_p$ como $E x+z$, com $E$ a síntese ortonormal de
$0\le j<193$ e $z\in Q\cap\mathcal D_p$, onde $Q$ designa a cauda
$j\ge193$ ou sua projeção. A retirada da cabeça preserva o domínio.
Decompomos $z=(u,d,o)$ em $[193,600)$, $[600,6000)$ e $[6000,\infty)$.
O bloco $d$ tem duas bandas, separadas em 3000. Os índices 192 e 193
são vizinhos em blocos distintos. Os 600 índices de $(x,u)$ abrangem
$[0,600)$. A prova a seguir age diretamente em $z$ no domínio, sem
pressupor convergência das truncagens de Legendre na norma de energia.

## 2. Normalizações e translações

Para auditar a montagem refletida da cabeça, tome $y=v/a$ para um
deslocamento $v\ge0$ e $\theta=1-y/2$. Denote por $R_{mn}(v)$ a
entrada da translação comprimida nos graus de mesma paridade. Se
$0\le v\le2a$, a substituição $t=x-y+1$ na integral de
$P_m(x-y)P_n(x)$ deixa $0\le t\le2-y$. As duas expansões em torno de
1 têm argumentos $1-t$ e $1-(2-y-t)$ e a primeira adquire o sinal
$(-1)^p$. Se $d_k$ é a convolução dos coeficientes
$2^i i![t^i]P_m(1-t)$ e $2^i i![t^i]P_n(1-t)$, a integral beta dá

$$
R_{mn}(v)=(-1)^p\frac{\sqrt{(2m+1)(2n+1)}}2
\sum_{k=0}^{m+n}\frac{2d_k}{(k+1)!}\theta^{k+1}.
$$

Assim $R_{mn}(0)=\delta_{mn}$. A reflexão dá a mesma entrada em
$-v$ e a parte aritmética é $-2\sum_q(\log r/\sqrt q)R_{mn}(\log q)$.
A representação integral da diferença de digamas dá a contribuição
arquimediana como $\alpha(0)\delta_{mn}$ mais a integral de
$\delta_{mn}-R_{mn}(v)$ com peso $2e^{-v/2}/(1-e^{-2v})$.
Para $v>2a$ o contato é nulo e o acréscimo diagonal é
$2(\arctan e^{-a}+\operatorname{atanh} e^{-a})$.
Dentro do intervalo, $s=v/(2a)$ converte o peso em
$F(s)/(2s)$, com $F(s)=4(2as)e^{-as}/(1-e^{-4as})$.
A divisão por $s$ usa $(1-\theta^{k+1})/s=\sum_{i=0}^k\theta^i$.
Isso confere tanto o fator $1/2$ quanto a soma cumulativa de
momentos em S44. No círculo $|1-2s|=3/2$ temos
$|\Im(2as)|\le b=3a/2<\pi$. A identidade para $|\sinh z|^2$ dá
$|F|\le2e^{5a/4}b/\sin b$, inclusive na singularidade removível.
A cauda uniforme a partir de 4096 termos é limitada por essa cota
vezes $3(2/3)^{4096}$. O momento de grau $i$ ganha o fator $1/(i+1)$.

O majorante espacial ponderado é

$$
c_0=\frac{764037484135305431626543303}{162966137462695201047838720}.
$$

Nos 131072 intervalos da malha, a função positiva de pesos $w$ é
constante por célula. O máximo de $\mathcal A w$ numa célula é
majorado pelo máximo das somas inteiras nos subintervalos separados
pelos 26 saltos fracionários, usando tetos dos pesos aritméticos na
escala $2^{48}$ e extensão por zero. A razão por $w$ dá a cota acima.
Por simetria, aplicando $2|ab|\le |a|^2v/u+|b|^2u/v$ com os pesos
dos dois pontos de cada contato, resulta $\mathcal A\preceq c_0 I$.
A iteração serve só para escolher pesos.

No Gram das translações da cabeça, os produtos têm grau no máximo
$768+2p$, menor que $2(385+p)$. A quadratura de Gauss é exata em
cada uma das 27 peças. Para conferir a recorrência de
[spatial.py](../NUMERIA_V186_M192/spatial.py), use
$F_n=(P_{n+1}-P_{n-1})/(2n+1)$ para $n>0$. Como $F_n(\pm1)=0$,
na integral da derivada de $F_n(x+d)F_m(x+e)$ sobre o contato
triplo, os extremos internos anulam o produto. Em $x=1$ só os
deslocamentos negativos contribuem. Quando $m+n$ é ímpar, a
reflexão dobra o termo, dando $2C_nC_m$ para
$C_n=\sum_{d<0}\kappa_d F_n(1+d)$, com $\kappa_d$ o peso do salto
normalizado $d$. Na inicialização com $P_0$ usam-se comprimentos
e a primitiva simples. Com $P_1$ a integração por partes dá a
borda e a diferença das duas integrais de graus vizinhos.
Esse cálculo preserva os cruzamentos entre potências primas.
A comparação das entradas coincidentes com a quadratura e as
linhas independentes de translação detecta divergências de sinal
ou de normalização. A validade dos intervalos exige também as
recorrências e o controle dos resíduos de Legendre de
[M31](../NUMERIA_V186_M31/PROOF.md).

## 3. Parte espectral e alocação de erros

Ponha $\Lambda=K_p^*\log(t/(2\pi))K_p$. Na transformada de
$e_n$ a fase real é $(-1)^{(n-p)/2}$. Pela derivada da integral
de Weber–Schafheitlin em $\lambda=1$, a derivada do zero do
recíproco de $\Gamma(1-|m-n|/2)$ e o sinal de $-\partial_\lambda$
cancelam a fase relativa. Fora da diagonal resulta a entrada positiva
$\sqrt{(2m+1)(2n+1)}/(|n-m|(m+n+1))$. Na diagonal a derivação
logarítmica dá
$[\psi(n+1/2)+\psi(n+3/2)]/2-\log(\pi a)$.
A derivada sob a integral é legítima pela ordem das funções de Bessel
na origem e pelo decaimento $O(x^{-1/2})$ de cada fator no infinito.
O termo $-\log(2\pi)$ já está em $\Lambda$.

Denote por $I_0$ a primitiva que se anula à esquerda. A identidade

$$
I_0e_n=\frac{a\,e_{n+1}}{\sqrt{(2n+1)(2n+3)}}-
       \frac{a\,e_{n-1}}{\sqrt{(2n+1)(2n-1)}}=u_ne_{n+1}-v_ne_{n-1}
$$

mostra que a cada passo o menor grau cai no máximo uma unidade.
Em $Q$ começa em $n_0=386+p$. As 40 primeiras primitivas se
anulam nos dois extremos, pois a média antes de cada passo é zero.
As identidades de Fourier valem após extensão por zero e também
para a cauda infinita por continuidade da primitiva. Em particular,
$\int t^{-2k}|K_pz|^2dt=\|I_0^k z\|^2$ e a coluna de cauda do
multiplicador $t^{-2k}$ usa $(-1)^k I_0^{2k}$.
Isso fixa o sinal do cruzado e exige projetar só no fim.
Os pares de graus possíveis no cruzado de ordem até 20 são
$n=2(193+i)+p$ e $m=2(192-j)+p$ com $i+j<20$, total de 210
por setor. Todos cabem no bloco baixo.

Escreva $\alpha=\log(t/(2\pi))+\sum_{k=1}^{20} c_k t^{-2k}+g$.
A expansão finita de Binet dá $c_k=(-1)^{k+1}4^k B_{2k}(1/4)/(2k)$,
em particular $c_1=-1/24$. No controle do resto, para
$\zeta=1/4+it/2$ e $v\ge0$ vale
$t^2/|\zeta^2+v^2|\le4+8v$, por minimização de
$|\zeta^2+v^2|^2/(t/2)^4$ como quadrático em $4/t^2$.
Usar $8v\le 28+4v^2/7$ no termo integral deixa os momentos
reais de índices 21 e 22. A cota para o deslocamento de
$\zeta^{-2j}$ vem da derivada real de ordem $2(21-j)$ de
$(1-iw)^{-2j}$, $w=1/(2t)$, limitada pelo fatorial crescente
$(2j)_{2(21-j)}$. Somando o resto elementar, as três parcelas
de [binetaudit.py](../NUMERIA_V186_M192R1/binetaudit.py)
limitam $|g(t)|$ por $Ct^{-42}$ em $t\ge1$.

Para $\|gK_pQ\|\le\epsilon$, abaixo de 1 aplicam-se a cota
de Poisson para $j_n$ e $|g|\le(11+\sum|c_k|)t^{-40}$.
Para um painel $[v,w]\subset[1,242]$, seja $X\ge aw$ com
$X<n_0$. A razão $j_{n+1}(x)/j_n(x)$ em $0<x\le X$, $n\ge n_0$,
é no máximo a raiz menor $q$ de $q+1/q=(2n_0+3)/X$.
Com efeito, em ordem suficientemente alta a razão tende a zero
pela série de Bessel. A recorrência para trás
$R_n=1/((2n+3)/x-R_{n+1})$ preserva $0<R_n\le q$ e a positividade.
Então $(\log j_{n_0})'\ge n_0/X-q=h>0$. As ordens de mesma
paridade têm fator geométrico $q^4$ na norma ao quadrado.
Integrando o envelope exponencial em $[0,w]$, a cota do traço é

$$
\frac{j_{n_0}(X)^2}{\pi h}
\left(\frac{2n_0+1}{1-q^4}+\frac{4q^4}{(1-q^4)^2}\right)
(1-e^{-2haw}).
$$

Cada painel contribui com esse majorante vezes $C^2v^{-84}$.
Acima de 242 basta $C^2\,242^{-84}$ por Plancherel. As integrais
limitadas são disjuntas, mesmo quando o majorante do traço inclui
frequências menores.

Se $b_n=2(u_n^2+v_n^2)$, a norma quadrática de uma primitiva
na cauda de menor grau $n$ é no máximo $b_n$ pela desigualdade
de Cauchy. A contabilidade resultante é a seguinte.

| Bloco | Tratamento |
|---|---|
| Cabeça | $H=E^*W_pE$ com recintos da forma exata, inclusive polo e translações. |
| Cruzado | $V=Q(\Lambda-\mathcal A)E+D_{\rm fr}$ e resto de norma $\epsilon+\rho$, onde $\rho=4ae^a(a/2)^{386}/386!$. |
| Cauda | Perda espectral $\tau=\epsilon+\sum_{k=1}^{20}(-c_k)_+\prod_{i=0}^{k-1} b_{n_0-i}$ e polo de perda $\pi_0=0$ ou $\pi_1=4ae^a(a/2)^{772}/(386!)^2$. |
| Reserva | De $2s$, $s=2^{-30}$, uma parcela $s$ controla o cruzado por Young com custo $e=(\epsilon+\rho)^2/s$ na cabeça. A outra permanece na forma física. |

As cotas de polo seguem da subtração do Taylor de grau 385 de
$e^{x/2}$ projetado em $Q$. A perda $\epsilon$ na cauda limita
$\langle K_pz,gK_pz\rangle$ e a do cruzado limita
$\langle K_pEx,gK_pz\rangle$. São dois blocos da mesma forma.
A perda clássica da M192 não se soma a $\tau$.

## 4. Duas formas positivas e seus acoplamentos

Sejam $U_0=K_p|_Q$, $X$ a multiplicação por $t^{-2}$ e
$D=\operatorname{diag}(b_{2j+p})$ na cauda. A identidade da primitiva
dá $U_0^*XU_0=I_0^*I_0$ em forma, com as compressões subentendidas.
Subtraindo-a de $D$ obtemos a soma dos quadrados
$|u_n z_j+v_{n+2}z_{j+1}|^2$ e $v_{n_0}^2|z_{193}|^2$.
Seja $T$ a soma parcial que guarda a borda esquerda e os elos
inteiramente internos a cada faixa finita. Assim
$0\preceq T\preceq D-U_0^*XU_0$. Retirar só as entradas fora da
diagonal de um elo não garantiria essa ordem.

Aplique o princípio variacional para $(X+s'I)^{-1}$ com $s'>0$
restringindo os testes à imagem de $U_0$. Com
$P=(D+s'I)^{-1}$ e $Y_0=P^{1/2}TP^{1/2}$ obtemos

$$
U_0^*(X+s'I)^{-1}U_0
\succeq (U_0^*XU_0+s'I)^{-1}
\succeq P^{1/2}(I-Y_0)^{-1}P^{1/2}.
$$

Temos $0\preceq Y_0\preceq \|D\|/(\|D\|+s')I$. Retêm-se
as potências de 0 até 6 de $Y_0$ na última inversa. Subtraindo
$(1+s')^{-1}I$ e integrando com fator $1/2$ fica a parte diagonal
$-\frac12\log D$ mais $Z_6$, a soma das seis correções.
Para justificar a integração, em intervalos compactos de $s'$ o
núcleo escalar subtraído tem sinal constante para cada valor
espectral de $X$ e sua integral parcial tem módulo limitado por
$|\log X|$. A integrabilidade segue da primitiva na origem e do
domínio no infinito. Em $D$ vale convergência monótona pois $b_n<1$.
As correções têm suporte finito e, na ordem $k$, decaem como
$O((s')^{-k-1})$. Logo são positivas as duas formas

$$
S=\Lambda_{QQ}+\tfrac12\log D+\log(2\pi)I-Z_6,
\qquad R=c_0 I-Q\mathcal A Q
$$

em $Q\cap\mathcal D_p$. A primeira usa a diagonal inteira até o
infinito. O achatamento exterior aplica-se depois, à parte retida.

A diagonal de referência é
$d_j=-\frac12\log b_{2j+p}-\log(2\pi)-c_0-\tau-\pi_p-2s$.
Como cresce, a matriz da cauda restante admite o minorante
$W_l\oplus W_b\oplus fI$, onde as bandas finitas retêm a diagonal
e $Z_6$ e $f\le d_{6000}$. Em ambos os setores os registros dão
$d_{600}>0{,}114$, $d_{3000}>1{,}72$ e $f>2{,}41$. Só $W_b$
e $fI$ precisam ser invertíveis aqui.

Sejam $F,U$ as sínteses em $[193,289)$ e $[193,1057)$ respectivamente.
Para $\xi=(t,w)$ ponha $B=[SF,RU]$ e
$C=\operatorname{diag}(F^*SF,U^*RU)$. As colunas de $F$ pertencem
ao domínio do operador logarítmico e o teste de $S$ é admissível.
As duas diferenças $S[z-Ft]$ e $R[z-Uw]$ são não negativas.
O ganho nas variáveis restantes é
$2\Re\langle z,B\xi\rangle-\xi^*C\xi$.
Ainda que os índices dos testes se sobreponham, a primeira diferença
consome o resto logarítmico e a segunda o resto das translações.

Por completamento de quadrados, eliminar $d$ custa
$\|V_bx+B_b\xi\|_{W_b^{-1}}^2$. Essa norma usa o produto com sinal
antes de somar as duas bandas. No exterior, defina
$P_o=(\mathcal A E)_o$, $Z_o=-(\mathcal A U)_o$. O custo exato a
majorar é

$$
f^{-1}\|\Lambda_{oE}x+\Lambda_{oF}t-P_ox+Z_ow\|^2.
$$

De fato, $Z_6$ não liga a faixa baixa ao exterior, e $D_{\rm fr}$
fica na faixa baixa. Com $y=1/128$ aplicamos Young uma vez aqui
para obter

$$
\frac{1+y}{f}\|P_ox-Z_ow\|^2+
\frac{1+1/y}{f}\,(x,t)^*L(x,t).
$$

Para conferir o primeiro termo por Parseval, a matriz mista é
$Z_o^*P_o=(\mathcal A U)_{<6000}^*(\mathcal A E)_{<6000}
-(\mathcal A U)^*\mathcal A E$. A subtração usa todas as linhas
a partir de zero e as translações brutas. Os traços positivos
nos registros são controles auxiliares. A semidefinição dos Grams
segue das identidades de Parseval.

No segundo termo, $L$ envolve simultaneamente 193 colunas da
cabeça e 96 colunas de teste. Para verificar a cota angular,
defina $\lambda_n=n(n+1)$, $n_*=12000+p$, $h_n=\lambda_{n_*}/\lambda_n$
e $r_m=\lambda_m/\lambda_{n_*}$. A entrada logarítmica no exterior
é $\sqrt{(2n+1)(2m+1)}/(\lambda_n(1-r_m h_n))$.
A soma geométrica até o grau 19 dá o Gram de Hankel de momentos
$\mu_j=\sum_{n=n_*,n_*+2,\ldots}(2n+1)h_n^j/\lambda_n^2$.
Somar a cada diagonal do ponto médio do Hankel o total dos raios
da linha dá um majorante na ordem de formas. A derivada de
$[x(x+1)]^{-j-1}$ dividida por $-(j+1)$ fornece as frações
parciais para Hurwitz. O teste integral monótono de passo 2
dá a outra inclusão usada em S44. Para qualquer vetor $v$ das
289 colunas, a norma quadrática do resto é no máximo

$$
\frac{\min(\mu_{40},\mu_0)\sum_m(2m+1)}
     {(1-\max_m r_m)^2}\,\sum_m r_m^{40}|v_m|^2
$$

por Cauchy–Schwarz. O Young interno de parâmetro $1/64$ combina
essa cota com o Gram truncado e garante o termo cruzado entre
cabeça e teste. Nenhum segundo débito de tradução é necessário.

## 5. Verificação do minorante por duas rotas

Seja $G$ a matriz de custo em $(x,t,w)$ definida pela soma de
$e\|x\|^2$, $\xi^*C\xi$, a norma quadrática das bandas altas
e o majorante exterior. Para $v=(x,u)$ e quaisquer coeficientes
$\xi$, a desigualdade já provada é

$$
W_p[Ex+z]\ge s\|z\|^2+
v^*\begin{pmatrix}H&V_l^*\\V_l&W_l\end{pmatrix}v
+2\Re\langle u,B_l\xi\rangle-(x,\xi)^*G(x,\xi).
$$

**Otimização da M192R1.** Escreva $M=G_{\xi\xi}$ e
$Y=[G_{\xi x},-B_l^*]$. O bloco de $G_{\xi x}$ das translações
recebe $-(1+y)Z_o^*P_o/f$, e o dos testes logarítmicos recebe
$+(1+1/y)L_{FE}/f$. As duas parcelas de baixa frequência recebem
o sinal negativo em $Y$. O termo a maximizar é
$-\xi^*M\xi-2\Re(\xi^*Yv)$. A Cholesky de ordem 960 dá $M\succ0$.
Logo o minorante $N$ em $v$ é a matriz acima com $G_{xx}$ retirado
de $H$ e com o acréscimo $Y^*M^{-1}Y$. O supremo é válido para
cada $v$ porque a desigualdade vale para toda $\xi$ e todo $z$.

**Teste direto.** Pode-se prescindir dessa maximização para demonstrar
um piso. Tome qualquer matriz diádica $B_0$ e use $\xi=B_0v$.
Sejam $P_xv=x$, $P_uv=u$ e $D_0v=(x,B_0v)$. A matriz a testar é

$$
N_{B_0}=\begin{pmatrix}H&V_l^*\\V_l&W_l\end{pmatrix}
+P_u^*B_l B_0+B_0^*B_l^*P_u-D_0^*G D_0.
$$

Assim a resolução central pode errar sem invalidar o teste.
Para um fator pontual $L_0$ com linhas já colocadas na ordem original,
verificar $\|N_{B_0}-L_0L_0^*-2\delta I\|_\infty<\delta$ certifica
$N_{B_0}\succeq\delta I$. Aqui a norma é a máxima soma de módulos
por linha, que domina a espectral do erro hermitiano. A mesma
justificativa permite substituir uma matriz de bolas por um ponto
médio simetrizado descontando da diagonal o majorante do erro de
linha, como na prova por Cholesky dirigida. O [teste direto](direct.py) verifica
a redução independentemente da inversão intervalar da métrica.
As duas rotas compartilham os lemas físicos e a montagem de entrada.

## 6. Segunda prova diádica do piso publicado

Use exclusivamente o caso recuperado da M192R1. Permute o índice
192 para o fim. Denote por $A,b,c$ os blocos de $N$, com $A$ de
ordem 599. A Cholesky dirigida com desconto do erro certifica
$A\succeq\ell I$. Tome $x_0$ o ponto diádico do teste refinado,
$r=b-Ax_0$ e $q=c-2\Re(b^*x_0)+x_0^*Ax_0$. Para o complemento
$\sigma=c-b^*A^{-1}b$ temos $q-\|r\|^2/\ell\le\sigma\le q$
pela identidade $q-\sigma=r^*A^{-1}r$.

Para obter um piso sem usar a solução exata, faça a mudança
$h=d+x_0t$ em um vetor arbitrário $(d,t)$ das 600 coordenadas.
Ao expandir a forma,

$$
N[d,t]=h^*Ah+2\Re(h^*rt)+q|t|^2
\ \ge\ \frac{\ell}{2}\|h\|^2+
\left(q-\frac{2\|r\|^2}{\ell}\right)|t|^2.
$$

Os extremos racionais em `refined_trial.trial.lo`,
`refined_trial.norm2_squared_upper` e
`refined_direction.norm_squared.hi` dão respectivamente

$$
q>2^{-n}+2^{-18},\qquad
\|r\|^2/\ell<2^{-480},\qquad
\|x_0\|^2<2^{2k}.
$$

Na última comparação subtrai-se 1 do quadrado da norma registrada,
pois a coordenada fixada vale 1. Os parâmetros são

| Paridade | $\ell$ | $k$ | $n$ | $\delta$ |
|---|---:|---:|---:|---:|
| Par | $2^{-372}$ | 181 | 12 | $2^{-376}$ |
| Ímpar | $2^{-360}$ | 174 | 10 | $2^{-364}$ |

Segue $q-2\|r\|^2/\ell>2^{-n}$. Em cada linha da tabela
$\delta\le\ell/4$ e $\delta(1+2\cdot 2^{2k})\le 2^{-n}$.
Como $\|d\|^2+|t|^2\le2\|h\|^2+(1+2\|x_0\|^2)|t|^2$,
concluímos $N\succeq\delta I$. Esta prova alternativa utiliza
os 599 pivôs complementares e a avaliação intervalar do resíduo.
Independe do sucesso da Cholesky final de ordem 600 e do piso
calculado para essa última matriz.

## 7. Transferência ao domínio infinito

Para toda a decomposição original $f=Ex+z$ vale

$$
W_p[f]\ge s\|z\|^2+\delta(\|x\|^2+\|u\|^2)
\ge\delta\|f\|^2,
$$

pois $s=2^{-30}>\delta$. Isso inclui vetores com $x=u=0$
e suporte inteiro acima do corte 6000. As duas paridades são
ortogonais também para a forma por simetria de reflexão. A soma
dá o piso comum declarado no início. O argumento cobre a geometria
física na largura auditada. Não identifica as matrizes, quadraturas
ou omissões do minorante histórico da S30, nem estende o resultado
a larguras maiores sem um novo controle.
