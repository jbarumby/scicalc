# V186S41 — Sylvester regularizada e Gram angular

## 1. Identificação da componente angular

Seja $E$ a cabeça física de uma paridade na janela racional da S37.
O corte da cauda permanece $N=1050$ por paridade. As primeiras
1024 linhas da cauda podem ser calculadas diretamente. Na parte
restante, com primeira graduação $n_*=4148+p$ para a paridade
$p$, a componente logarítmica arquimediana do cruzado tem entradas
$$
L_{nm}=\frac{\sqrt{(2n+1)(2m+1)}}{n(n+1)-m(m+1)} .
$$
Essa expressão vem do núcleo de Weber–Schafheitlin derivado na S37.
A fase dos modos de Fourier–Legendre já foi incorporada. O operador
físico mantém as translações com seus sinais e o polo da paridade.
As translações de 23 entram uma vez. O cap $49/25$ da V87 fica fora
da rota física S41, pois seu projetor é o complemento localizado.

## 2. Problema de Sylvester em operadores limitados

No espaço da cauda não capturada seja $A$ o operador diagonal
positivo auto-adjunto com autovalores $\lambda_n=n(n+1)$. No
espaço finito de cabeça $B=\operatorname{diag}(\beta_m)$,
$\beta_m=m(m+1)$. Escreva $u_n=\sqrt{2n+1}$,
$v_m=\sqrt{2m+1}$. O vetor $u$ está fora de $\ell^2$, mas
$$
\|A^{-1}u\|^2
 = \sum_{n\equiv p,\ n\ge n_*}\frac{2n+1}{\lambda_n^2}
 \le \sum_{n\ge n_*}\left(\frac1{n^2}-\frac1{(n+1)^2}\right)
 =\frac1{n_*^2}.
$$
A notação $A^{-1}u$ designa aqui a sequência definida componente
a componente. A fonte $(A^{-1}u)v^*$ é um operador limitado de
posto um. No espaço de Banach dos operadores limitados entre
cabeça e cauda, a transformação $\Phi(X)=A^{-1}XB$ satisfaz
$\|\Phi\|\le q=\max_m\beta_m/\lambda_{n_*}<1$.
Logo $I-\Phi$ tem inverso em norma de operador e
$$
L-A^{-1}LB=(A^{-1}u)v^*,\qquad
L=\sum_{j\ge0}A^{-j-1}u(B^jv)^* .
$$
O convergente satisfaz a equação por telescopagem. A diferença
de duas soluções $D$ satisfaria $\|D\|\le q\|D\|$, o que
prova unicidade. Em cada entrada, a série escalar recupera
$L_{nm}$ acima. Essa demonstração opera inteiramente no espaço
de operadores limitados. A expressão formal $uv^*$ não define
um operador para o contradomínio $\ell^2$.

## 3. Hankel com termos cruzados

Retenha $r$ termos. Seja $V_r$ a matriz com colunas $B^jv$
e $F_r$ a matriz com colunas $A^{-j-1}u$, $0\le j<r$.
Então $L_r=F_rV_r^*$ e
$$
L_r^*L_r=V_r\Gamma_rV_r^*,\qquad
(\Gamma_r)_{jk}=\sum_{n\equiv p,\ n\ge n_*}
    \frac{2n+1}{\lambda_n^{j+k+2}} .
$$
Para $r=2$ e um modo com $\beta_m>0$, omitir $j\ne k$
subtrai da diagonal do Gram o termo estritamente positivo
$2v_m^2\beta_m(\Gamma_2)_{01}$. Logo a soma diagonal isolada
falha como majorante em ordem de Löwner. O controle
numérico registra os extremos diádicos desse contraexemplo.

Para calcular os momentos, normalize $\Lambda=\lambda_{n_*}$,
$\mu_s=\Lambda^s(\Gamma_r)_{jk}$ com $s=j+k$.
Isso troca as colunas de $V_r$ por
$v_m(\beta_m/\Lambda)^j$. O código soma as 128 primeiras
parcelas da paridade com Arb. Para o primeiro índice omitido
$M$, a função $f_s(x)=(2x+1)/(x(x+1))^{s+2}$
é positiva e decrescente em $x\ge1$. Por comparação com a
integral de passo dois, a cauda normalizada está em
$$
\left[
\frac{\Lambda^s}{2(s+1)\lambda_M^{s+1}},
\quad
\frac{\Lambda^s}{2(s+1)\lambda_M^{s+1}}
+\frac{\Lambda^s(2M+1)}{\lambda_M^{s+2}}
\right].
$$
Os dois extremos são racionais exatos. No código, intersecta-se
esse recinto com uma avaliação independente em Arb de zeta de
Hurwitz. Para provar a fórmula, ponha $k=s+1$ e use as frações
parciais de $[x(x+1)]^{-k}$. O coeficiente de $x^{-h}$ é
$(-1)^{k-h}\binom{2k-h-1}{k-h}$; por reflexão o coeficiente
de $(x+1)^{-h}$ leva o fator adicional $(-1)^h$.
Derivar, dividir por $-k$ e somar a progressão de passo dois
dá a expressão usada no código. A interseção preserva a
direção de ambos os recintos.

A regra gaussiana de dois nós para a medida
$\sum_n (2n+1)\lambda_n^{-2}\delta_{\Lambda/\lambda_n}$
é certificada separadamente. Resolve-se a ortogonalidade do
polinômio mônico de grau dois em relação a $1,x$; discriminante,
nós em $(0,1)$ e pesos positivos são verificados em Arb.
A divisão por esse polinômio prova exatidão até grau três.
Essa regra é um controle do problema de momentos e não
substitui as integrais físicas de digama ou de primos.

## 4. Majorante em ordem de Löwner

Com $R_r=L-L_r$, a cauda da série dá
$$
\|R_r\|\le\epsilon_r=\frac{q^r}{1-q}\|A^{-1}u\|\|v\|.
$$
Young na imagem do operador dá
$$
L^*L\preceq(1+\eta)V_r\Gamma_rV_r^*
 +(1+1/\eta)\epsilon_r^2 I.
$$
Para um débito direcional, escreva $q_m=\beta_m/\Lambda$ e
$R_r=J_r\operatorname{diag}(q_m^r)$ pela fórmula geométrica
de cada entrada. Então
$$
\|J_r\|_{\rm HS}^2
 \le \frac{\mu_{2r}\|v\|^2}{(1-q)^2},\qquad
R_r^*R_r\preceq
\frac{\mu_{2r}\|v\|^2}{(1-q)^2}\operatorname{diag}(q_m^{2r}).
$$
Como $\mu_{2r}\le\mu_0$ e $q_m\le q$, esse débito
é majorado pelo débito escalar. Fora da banda capturada,
a parte espacial e a parte logarítmica continuam combinadas
por Young. Nas linhas capturadas, preserva-se a soma com
sinal antes de formar o Gram.

Para dar uma realização numérica de $\Gamma_r$, constrói-se
a matriz de pontos médios diádicos da Hankel normalizada.
Sua incerteza $E$ tem raios simétricos $\rho_{jk}$.
Para todo vetor $z$,
$$
|z^* E z|
 \le \sum_{jk}\rho_{jk}|z_j||z_k|
 \le\sum_j\left(\sum_k\rho_{jk}\right)|z_j|^2 .
$$
Assim, somar as linhas de raios na diagonal dá uma majorante
em ordem de Löwner. Os recintos fora da diagonal não são
substituídos isoladamente por seus extremos superiores.
A congruência por $V_r$ preserva essa ordem. Os recintos
exportados para a majorante calculada contêm a matriz central
exata e seus débitos, com a mesma convenção no teste de Schur.

## 5. Ponte para os pilotos físicos

O cálculo parte do piso físico da cauda da S37
$T\succeq d_aQ_a+d_bQ_b$, incluindo as duas regiões da
cauda e todo o complemento infinito. A cabeça física $H$
é remontada no mesmo núcleo. Os produtos espaciais são
calculados por pedaços na janela física e os polos são
tratados com a normalização da S37. A separação do log
e das correções da digama é uma identidade com erro
dirigido no cruzado e preserva os sinais.

O teste aplica Cholesky dirigida após subtrair um deslocamento
explícito do minorante de Schur. Um pivô sozinho não é um
piso em norma. Os pilotos em dez, onze, doze e dezesseis modos
são reconstruções independentes. A documentação de dependências
identifica os originais ausentes da S39/S40. A comparação
com a cota geométrica válida da cadeia S38 usa a mesma
cabeça física e os mesmos débitos arquimedianos, de modo a
isolar a troca de majorante logarítmico. As duas majorantes
são comparadas por certificados de Schur. Isso não exige
ordenar uma em relação à outra em todas as direções.

[Cotas arquimedianas e montagem física](PHYSICAL_PROOF.md) ·
[Resultados físicos](SCHUR_CERTIFICATES.json) ·
[Direções de margem pequena](CRITICAL_DIRECTIONS.json) ·
[Auditoria das fontes](SOURCE_AUDIT.md)

## 6. Ângulo, Gaunt e potências do multiplicador

As regras de seleção de Gaunt vêm do acoplamento das
representações angulares e podem ser verificadas pela álgebra
dos polinômios de Legendre. Os comutadores de Casimir e os
operadores de subida e descida são verificados sobre suas
bases finitas. A soma das duas translações truncadas
associadas a cada potência prima preserva a paridade pela
reflexão e tem acoplamentos de grau arbitrariamente alto.
A representação espacial exata é por polinômios em intervalos
de contato com extremos dependentes de $\log q$. A regra
triangular da multiplicação de Legendre não implica que essa
operação tenha uma banda finita.

Se $P_K=KK^*$, a diferença entre o multiplicador de
quarta potência comprimido e o quadrado da compressão
de $M=t^{-2}$ é a forma de vazamento
$K^*M(I-P_K)MK$, nos domínios comuns. Para os modos de
alto grau, primitivas clamped demonstram quando a imagem de
$MK$ permanece em $\operatorname{ran} K$. Colocar um
projetor adicional $Q_{1050}$ entre os fatores cria outro
defeito. Ele é a passagem pela única linha de grau
$2100+p-2$ adjacente à fronteira e tem coeficiente
positivo explícito. Em particular, potências altas da
digama na S41 usam primitivas completas antes da projeção.

[Prova e testes Gaunt e compressão](ANGULAR_GAUNT_PROOF.md) ·
[Resultados racionais](GAUNT_CLEBSCH_GORDAN.json)

O conjunto físico certificado é a união de cada piloto
finito com a cauda infinita correspondente. O restante da
cabeça de 1050 continua em aberto. K400 é um minorante
histórico de Schur, cuja ponte com a forma física S30 segue
pendente. L2, L3 e RH permanecem abertos.
