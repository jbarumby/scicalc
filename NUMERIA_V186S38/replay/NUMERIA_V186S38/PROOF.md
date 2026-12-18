# V186S38 — Correção residual no mesmo operador físico de Weil

## Operador, espaços e dados

A prova usa a forma física da S37 na largura racional autenticada,
com o domínio de forma logarítmico e as duas paridades separadas.
Escreva $W=K^*M_\alpha K-A+P_{\rm polo}$, na notação da S37.
O operador $A$ contém as treze potências primas, incluindo as duas
translações associadas a 23. A rota física usa esse termo uma vez.
A S38 conserva os 1050 modos de Legendre de cabeça por paridade.
A cauda $Q=Q_{1050}$ continua infinita. O cap localizado $49/25$
da V87 tem outro projetor e outro débito de Young, e fica fora deste
cálculo físico.

Seja $E$ a síntese isométrica dos primeiros seis modos pares ou
sete ímpares. Para $T=QWQ$ no sentido de formas, $H=E^*WE$ e
$C=QWE$, a S37 fornece $T\succeq D=d_aQ_a+d_bQ_b\succ0$.
Aqui $Q_a$ contém as primeiras 1024 linhas da cauda e $Q_b=Q-Q_a$.
Os extremos dirigidos para $d_a,d_b$ vêm do mesmo certificado
que contém $H$ e o Gram espacial restante. A S38 repete o
manifesto completo da S37 publicado no commit
9f58bce9190bdbe0f682d05a3b10869fec6ee186.

## Digama e estrutura do núcleo logarítmico

No produto com o complemento, separe
$$
\alpha(t)=\log(t/(2\pi))-\frac1{24t^2}+r(t).
$$
A dupla primitiva de um modo Legendre de grau pelo menos dois
tem suporte no intervalo original. Assim $K^*t^{-2}K$ em
pareamentos com $Q$ tem somente a diagonal e as bandas de
graus $n\pm2$. As colunas do cruzado $C$ da S38 ficam fora
dessas bandas. A parte retida tem interpretação por adjunção
nos pareamentos com $Q$, mesmo para vetores de cabeça aos
quais o multiplicador isolado $t^{-2}$ não se aplica em
$L^2$. Binet e a concentração evanescente dão
$\|M_r KQ\|\le9{,}8561\cdot 10^{-13}$.
O erro $\epsilon$ do cálculo inclui também a norma de
$QP_{\rm polo}$, majorada por $2\|Qv_p\|\|v_p\|$ pela S31.
O efeito da digama no bloco $H$ permanece o integral físico
completo da S37. [Demonstração da remoção dirigida](DIGAMMA.md)

Para $n\ge l$ na cauda não capturada e $m$ de cabeça,
a entrada logarítmica é
$\sqrt{2n+1}\,w_m/(\lambda_n-\lambda_m)$, em que
$w_m=\sqrt{2m+1}$ e $\lambda_j=j(j+1)$.
Ponha $b_m=\lambda_m/\lambda_l$ e $u_n=\lambda_l/\lambda_n$.
Após retirar $\sqrt{2n+1}/\lambda_n$, a linha tem os quatro
vetores $v_j=(w_m b_m^j)_m$, ponderados por $u_n^j$
para $0\le j<4$. A componente restante tem módulo no máximo
$w_m b_m^4/(1-b_m)$. Com pesos $a_j=2^{-3j}$,
$0\le j\le4$, e $s=\sum_j a_j$, Cauchy–Schwarz dá
a majorante de Gram
$$
\frac{s}{l^2}\left[
\sum_{j=0}^3\frac{v_jv_j^*}{a_j}
+\frac{\dim E}{a_4}\operatorname{diag}
\left(\frac{w_m^2 b_m^8}{(1-b_m)^2}\right)_m
\right].
$$
Usa-se $\sum_{n\ge l}(2n+1)/\lambda_n^2=l^{-2}$,
por telescopagem. Nas 1024 linhas capturadas a subtração
das translações preserva o sinal da resposta logarítmica.
No restante, Young combina o Gram espacial autenticado
com essa cota logarítmica de baixo posto. O controle
independente com $X=0$ usa uma expansão de posto dois.
Ele testa a troca de cada débito de S37 separadamente.

## Aproximação de Galerkin e identidade de Schur

Seja $Z$ a síntese dos dois primeiros modos da cauda da
paridade, de graus $2100+p,2102+p$. A aproximação é
$ZX$, onde $X$ é o ponto diádico selecionado pelo sistema
de Galerkin após retirar o resto $r$ e o polo do cálculo
dos blocos cruzados. No bloco de ensaio inclui-se a banda
exata de $-t^{-2}/24$. Para as translações, os produtos
de polinômios no suporte de contato são integrados com
a regra polinomial exata de Gauss–Legendre de ordem 2104.
A quadratura integra grau até 4207. Os nós e os pesos
positivos são dirigidos em Arb e recebem o jacobiano
afim. A pequena faixa de contato de 23 tem recinto
próprio pela desigualdade $|P_j|\le1$; usa-se esse
recinto no lugar da quadratura para 23. Os três
recintos simétricos de $Z^*TZ$ são cotejados com
a rota independente da S37. A seleção do ponto $X$
usa os pontos médios. O teste final usa recintos
e independe da exatidão da seleção.

Para $Y=C-TZX$, vale exatamente
$$
C^*T^{-1}C=C^*ZX+X^*Z^*C-X^* Z^*TZ X+Y^*T^{-1}Y .
$$
A expansão segue de $Y=C-TZX$ e da simetria de $T$.
As colunas de $Z$ estão no domínio do operador, por
serem polinômios de suporte físico compacto cuja resposta
é $O(1/t)$. Como $T\succeq D$, segue
$Y^*T^{-1}Y\preceq Y^*D^{-1}Y$.

Escreva $Y=Y_{\rm main}+R$ para a decomposição após
tirar $r$ e o polo dos cruzados. Então
$$
R^*R\preceq\epsilon^2(I+X^*X)
$$
pela ortogonalidade das sínteses $E$ e $Z$. O termo
variacional tem erro superior
$\epsilon[\delta I+(1+1/\delta)X^*X]$ para
$\delta=1/256$, por Young no cruzado e a cota em
norma no bloco $Z^*TZ$. Esta aplicação cobra o
erro do termo variacional e a anterior cobra o erro
da resposta residual, as duas parcelas distintas da
identidade exata.

Como $ZZ^*$ está em $Q_a$, comuta com $D$.
A projeção $Z^*Y_{\rm main}$ é computada diretamente.
Na parte ortogonal às colunas $Z$, seja $G_0$ a
majorante dirigida do Gram cruzado ponderado, obtida
por excluir essas duas linhas da soma capturada e
usar o Gram restante da S37. Para o bloco de cauda
exterior à subbase de ensaio, a entrada logarítmica
em módulo é no máximo $1/|m-n|$. Por paridade,
cada coluna fora da diagonal tem norma menor que
1. A subbase tem duas colunas, logo contribui com
$\sqrt2$. Somam-se a norma espacial de 4,702518
e a cota da banda $-t^{-2}/24$, limitada também
pela soma do erro logarítmico antigo e do resto
corrigido. Denote a soma por $\gamma$.
Assim
$$
Y_{\rm main}^*D^{-1}Y_{\rm main}\preceq
(Z^*Y_{\rm main})^*(Z^*Y_{\rm main})/d_a+
(1+\eta)G_0+(1+1/\eta)\gamma^2 X^*X/d_a .
$$
Aplicar Young com $\nu=1/128$ à soma $Y_{\rm main}+R$
fornece o limite final para toda a cauda, sem quadratura
espectral para o resto infinito.

## Certificação e comparação

O script exporta $X$ diádico, os recintos de $Z^*Y$,
a matriz majorante de $Y^*T^{-1}Y$, o termo variacional
majorado e os extremos inferiores da Cholesky. Aplica
Cholesky dirigida ao minorante de Schur **depois de
subtrair** o piso proposto. Assim o piso é verificado
por uma desigualdade matricial, em vez de ser inferido
do menor pivô. O amortecimento unitário funciona nos
dois setores. O piso da forma no espaço do piloto
mais a cauda vem da congruência exata da S37, usando
$\|C\|^2\le d_b\|G_{\rm direct}\|$.

Os pisos de Schur resultantes são $2^{-39}$ para seis
modos pares e $2^{-40}$ para sete ímpares. A nova
cota sem ensaio confirma os mesmos pisos. Portanto o
fechamento frente à S37 decorre do refinamento dos
dois débitos e também é demonstrado com correção
residual de Galerkin. No controle independente, cada
troca isolada ficou inconclusiva para os pesos testados.
A comparação preserva a distinção entre um pivô
negativo do minorante antigo e um testemunho de
negatividade física.
[Correção residual](RESIDUAL.json) · [Sem ensaio](ZERO_X.json) ·
[Comparação com S37](COMPARISON.json)

A verificação histórica S30 é separada da prova física.
Ela autentica os cruzados NMRD1, recalcula a métrica
$G_{400}$ com inteiros e explicita a inclusão
condicional da cabeça histórica em coordenadas
Legendre. A ponte de operador permanece aberta.
$K400$ é um minorante histórico de Schur.
O conjunto certificado ainda deixa em aberto os demais
modos da cabeça física de 1050 por paridade.
[Auditoria histórica](HISTORICAL_BRIDGE.md)
