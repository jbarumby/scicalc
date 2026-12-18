# NUMERIA V186-S31 — Símbolo V85 e absorção parcial em N = 1050

## Dados e escopo

A largura racional da V85 é exatamente a que consta nos dois membros do artefato de preparação empregado na S30. Os hashes de transporte e membros foram conferidos. A prova abaixo é para o símbolo regular de 12 potências primas até 19, com 23 na borda e 25 ainda inativo. Usamos o recibo S30 para fixar o significado do corte anterior. Ele certifica condicionalmente a cabeça finita N = 1000, retém um complemento exterior a partir de N = 3600 e usa débitos próprios. O piso de congruência da cabeça ou seu piso físico não pode ser entendido como o piso $B\succeq(4/25)I$ da S27B.

O arquivo original `absorption_requirements.json`, o relatório S31 e os certificados de origem S27B/S28 não foram recuperados das fontes consultadas. O valor $4/25$ é a premissa numérica solicitada. O recálculo registra seus próprios expoentes em `absorption_recomputed.json` e mantém uma trilha independente desses documentos. Usa os parâmetros pedidos com a seguinte interpretação explícita: $M=15$ é a maior ordem de derivação certificada, $S=31$ é a ordem do resto de Taylor e $J=75$ é o número de seções de frequência. Cada seção tem 120 células de comprimento $1/2$, totalizando 9.000 células em $[0,4500]$.

## 1. Símbolo assinado e derivadas

Com $u_q=\log q$ e $a_q=2\log p/\sqrt q$ para $q=p^r$, ponha

\[
P(t)=\sum_q a_q\cos(u_qt),\qquad m(t)=\Re\psi(1/4+it/2)-\log\pi-2-P(t).
\]

Para cada $0\le k\le M$, temos $\sup_t|P^{(k)}(t)|\le A_k=\sum_q a_qu_q^k$. Todas as amplitudes da cota são positivas. Em cada célula $|t-c|\le h=1/4$, calculamos os coeficientes centrais assinados, usando as fases $\cos, -\sin, -\cos, \sin$. Avaliamos o polinômio de Taylor de grau $S-1$ de $P^{(k)}$ em $[-h,h]$, com resto majorado por $A_{k+S}h^S/S!$. A interseção com $[-A_0,A_0]$ estreita o recinto de $P$. O cálculo retém cancelamentos entre os termos em cada coeficiente. Utilizamos o módulo $21$ da V85 apenas depois de validar $|m|<21$ sobre toda a cobertura.

Para $x>0$, a série de frações parciais de $\Re\psi(x+iy)$ tem parcelas relevantes $-(n+x)/((n+x)^2+y^2)$ crescentes em $y\ge0$. Os extremos Arquimedianos de cada célula são obtidos em Arb usando essa monotonicidade. Na rota direcional, $m_j=m-\beta_j$, com $\beta_j$ racional extraído do artefato MPFR V129 autenticado. Assim $d_i=\max(0,-\inf m_j(I_i))$ é um majorante da parte negativa direcional. Um $\beta_j$ já incluído na montagem só entra no bloco residual se corresponder a uma parcela ainda devida.

## 2. Normalização e cauda evanescente

Usamos $L^2([-a,a],dx)$, a base $e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$ e a transformada sem prefator $Ff(t)=\int f(x)e^{-itx}\,dx$. Em uma paridade a medida das frequências positivas é $dt/\pi$. A identidade

\[
F e_n(t)=(-i)^n\sqrt{2a(2n+1)}\,j_n(at)
\]

segue da transformada de Legendre. Ao retirar a fase comum $(-i)^p$ da paridade $p$, os sinais são $+,+,-,-$ por graus consecutivos. Em 24 casos, confrontamos de maneira independente a normalização por integração racional da série de Taylor e por Bessel cilíndrica Arb. A projeção ortogonal que exclui os primeiros $N$ modos por paridade tem primeiro grau $n=2N+p$. Se o complemento físico também exclui as direções enriquecidas, é um subespaço desse complemento Legendre e a cota em norma não aumenta.

Para um corte de frequência $r$ em que $ar\le X<n$, use $A=(2n+3)/X$ e $q=2/(A+\sqrt{A^2-4})$. A recorrência regressiva das razões de Bessel preserva $[0,q]$, pois $q(A-q)=1$. A solução $xj_n(x)$ é positiva nessa faixa, como segue da sua EDO e das condições em zero. A assíntota em grau fixa a indução regressiva. Da identidade para $j_n'$ segue que podemos usar $\sigma\le n/X-q$, com $\sigma>0$. Logo, para $0\le t\le r$,

\[
0\le j_{n+2k}(at)\le j_n(X)q^{2k}e^{-\sigma a(r-t)}.
\]

Arredondamos $X,q$ para cima, $\sigma$ para baixo e o módulo do valor âncora para cima. O valor de $j_n(X)$ é encerrado por $\sqrt{\pi/(2X)}J_{n+1/2}(X)$ em Arb a 4608 bits. O fator com pesos lineares é $W=(2n+1)/(1-q^4)+4q^4/(1-q^4)^2$. Para a célula $I_i=[u_i,v_i]\subset[0,r]$, a sua contribuição de concentração obedece

\[
g_i\le \frac{|j_n(X)|^2W}{\pi\sigma}\, e^{-2\sigma a(r-v_i)}\left(1-e^{-2\sigma a(v_i-u_i)}\right).
\]

O débito direcional de baixa frequência é dominado por $\sum_i d_i g_i$. Trata-se de um majorante da norma de $Q_NF^*(m_j)_-FQ_N$, com as células e paridades tratadas separadamente. A soma calculada não depende de nenhuma distribuição conjectural dos zeros. Ao contrário de multiplicar toda a concentração pelo teto uniforme 21, ela retém as células com perda menor e as regiões sem perda.

No corte comum $r=1339{,}5$, a versão uniforme dá cotas superiores dirigidas 4,5946 e 2,4040. A versão assinalada por frequência reduz os tetos para $6{,}6229\times10^{-2}$ e $2{,}8378\times10^{-2}$. Os orçamentos ainda disponíveis, quando o piso e os termos pertencerem à mesma decomposição, são pelo menos $9{,}3771\times10^{-2}$ e $1{,}3162\times10^{-1}$, incluindo a cobrança conservadora de borda e do polo exterior caso estejam em aberto. No setor ímpar também foi verificado $r=1340$.

Para uma cota em ordem de Loewner que distingue graus, sejam $P_1$ o bloco de modos $1050\le i<1066$ de uma paridade e $P_2=Q_{1066}$. Para a parte negativa de baixa frequência $A\succeq0$, temos $P_1AP_1\preceq d_{1050}P_1$ e $P_2AP_2\preceq d_{1066}P_2$, com $d_k$ obtido pela mesma fórmula de concentração no corte $k$. A desigualdade de Cauchy–Schwarz para $A^{1/2}$ e os pesos $32/33$ e $1/33$ dão

\[
A\preceq (33/32)d_{1050}\,P_1+33d_{1066}\,P_2.
\]

O coeficiente do segundo bloco é no máximo $1{,}3985\times10^{-5}$ no setor par e $9{,}5146\times10^{-6}$ no ímpar. Os coeficientes do primeiro bloco são $6{,}8298\times10^{-2}$ e $2{,}9265\times10^{-2}$. Os recintos incluem os cruzados entre os dois blocos. O JSON também registra cortes alternativos em 1058 e 1082.

## 3. Polos e resíduos externos

No espaço físico, o polo completo é $2(-1)^p v_pv_p^*$, com $v_p=P_p e^{x/2}$. Como $Q_N$ anula os polinômios abaixo de grau $2N$, a série de Taylor fornece

\[
\|Q_Nv_p\|\le \sqrt{2a}\,e^{a/2}\frac{(a/2)^{2N}}{(2N)!}.
\]

A diagonal negativa do polo ímpar tem norma no máximo $2\|Q_Nv_p\|^2$. O polo completo par é positivo. O cruzado físico tem norma no máximo $2\|v_p\|\|Q_Nv_p\|$, antes de qualquer congruência da cabeça. Quando um polo localizado integra a cabeça arquivada, a regra correta é subtrair a expressão já contabilizada do polo completo e limitar apenas o que falta. Para a cabeça completa $P$ e complemento $Q$ isso conserva os termos $Pv_p(Qv_p)^*$ e o adjunto, além da diagonal de $Q$. A etapa nova não identifica independentemente qual parcela do polo V97 já foi cobrada na S30.

Se a separação de borda V85 é usada com $\Omega=150\,000\,000$ e $\eta=8/15$, reproduzimos por Binet margens estritamente positivas para o símbolo regular a partir de $21\,000\,000$ e para a região acima de $\Omega$ após a reserva de Young. O débito conservador de borda abaixo de $\Omega$ é $48\,000\,000\gamma+\varepsilon$. Os expoentes de $\gamma$ e $\varepsilon$ são reproduzidos na saída. Essa cobrança depende do uso da separação V85 e só é adicionada se a borda correspondente ainda não foi contabilizada. Não transferimos a regra GL120 V85 para a quadratura GL144 da S30. Os restos de projeção, de quadratura, de localização e os débitos do corte 3600 não são reutilizados como se fossem do corte 1050.

## 4. Critério de Birman–Schwinger e teste residual

Suponha que a decomposição identificada sobre o mesmo complemento seja $H\succeq B-E-UU^*$, onde $B\succeq bI$ com $b=4/25$, $E\preceq eI$ com $e<b$, e $U$ reúne os canais negativos ainda em aberto. Para $B_e=B-eI$,

\[
I-U^*B_e^{-1}U\succ0\quad\Longrightarrow\quad B_e-UU^*\succ0.
\]

O resultado segue da congruência por $B_e^{1/2}$ e da igualdade das normas de $X^*X$ e $XX^*$. Para propostas pontuais $X$, use $Z=U-B_eX$. A identidade de inversa residual dá

\[
U^*B_e^{-1}U=X^*U+U^*X-X^*B_eX+Z^*B_e^{-1}Z
\preceq X^*U+U^*X-X^*B_eX+\frac{Z^*Z}{b-e}.
\]

Esta forma explora direções de grande piso de $B$ sem substituir todo o inverso por $(b-e)^{-1}I$. `birman.py` aplica o teste dirigido a recintos finitos fornecidos, incluindo a revalidação do piso. O orçamento escalar baixo acima é uma aplicação suficiente parcial da mesma condição. Os controles finitos e a relação abstrata não autenticam o operador original S28.

As frequências de $1339{,}5$ a $4500$, os canais restantes acima de $4500$ e os cruzados externos exigem um majorante residual direcional. A cota global não ponderada de Binet para a perda regular a partir de $4500$ é da ordem de 8,44, acima da reserva disponível. A positividade dessa região não decorre desse orçamento. Também faltam a extensão real da cabeça de 1000 a 1050 e a identificação de todos os débitos externos nas mesmas coordenadas. Os indicadores N1050, L2, L3 e RH permanecem falsos.
