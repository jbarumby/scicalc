# V186S44 · Certificação física por blocos

Fixamos a largura racional da S43 e o corte \(N=1050\) por paridade. Nos pilotos, \(E_{h,p}\) é a síntese dos primeiros \(h\) modos ortonormais da paridade \(p\), e \(Q_{1050,p}\) contém todos os índices Legendre a partir do corte. A forma testada é \(W_p\) no espaço \(E_{h,p}\oplus Q_{1050,p}\), com o domínio de forma logarítmico da S37. As treze translações, incluindo 23, usam os pesos físicos. A positividade do Schur equivale à positividade neste espaço quando a cauda é coerciva. A cadeia independe de RH.

## Um modelo de Taylor para todos os momentos

A função da integral de contato é
\[
F(s)=2 e^{as}\frac{2as}{\sinh(2as)},\qquad 0\le s\le1.
\]
A singularidade em zero é removível. Em \(s=(1+x)/2\), ponha \(z=a(1+x)\). Usamos \(|x|=3/2\) com \(b=3a/2<\pi\), condição dirigida em Arb. Como
\[
|\sinh(u+iv)|^2=\sinh^2u+\sin^2v\ge(\sin b/b)^2(u^2+v^2)\quad(|v|\le b),
\]
o módulo do integrando é limitado por \(B=2e^{5a/4}b/\sin b\). Vale a mesma cota para \(x=1-2s\). Os coeficientes de Taylor são calculados com séries em Arb na expressão \(4z e^{-z/2}/(1-e^{-2z})\), centrada em \(z=a>0\). Por Cauchy, o resto uniforme de \(n\) coeficientes em \(|x|\le1\) é no máximo \(B(2/3)^n/(1-2/3)\).

No lado positivo, \(\int_0^1 x^k(1+x)^j\,dx=\sum_{r=0}^j {j\choose r}/(k+r+1)\). No lado negativo, a reflexão dá \((-1)^k k!j!/(k+j+1)!\). A mudança de variáveis introduz \(2^{-(j+1)}\). Integramos a série truncada com denominadores racionais exatos e limitamos a contribuição do resto ao momento de ordem \(j\) pelo resto uniforme dividido por \(j+1\).

## Convolução de contato na variável refletida

A convolução inteira da S42 fornece os coeficientes \(b_k\) tais que a correlação de contato vale \(\sum_{k\ge1}b_k(1-y/2)^k\). A ortogonalidade de Legendre determina o valor em \(y=0\). Com \(y=2s\), temos
\[
\frac{(1-s)^k-1}{s}=-\sum_{j=0}^{k-1}(1-s)^j.
\]
A parcela arquimediana regularizada é uma soma dos momentos refletidos, ponderados pelos coeficientes da convolução e pela normalização de Legendre. As translações usam a mesma variável e conservam os sinais, inclusive o fator \((-1)^p\) da convolução ímpar. Os testes comparam arquimediano, translações e polo separadamente com a S43.

No Gram espacial, o suporte de cada translação é constante em cada intervalo de contato. O grau do produto é no máximo \(2\max m\) e a regra de Gauss–Legendre de ordem \(\max m+1\) é exata em cada peça polinomial. A cota angular de Gram usa os mesmos somatórios e a mesma prova S41. Os valores de Hurwitz comuns são calculados uma vez por paridade e reutilizados nas frações parciais.

## Três pisos e Schur

A [cota de três bandas](BANDS.md) aumenta simultaneamente os pisos de \(T=Q_{1050,p}W_pQ_{1050,p}\), mantendo as projeções 512 e 1024 da S43. A inversão da ordem de Löwner conserva os Grams assinados de logaritmo menos translações antes da estimativa de Young. O [teorema das potências inversas](INVERSE_POWER.md) identifica exatamente a correção que passa a contribuir no prefixo 1031. Para os pilotos numericamente executados nesta etapa, esse mapa esparso é vazio. O resíduo arquimediano e o cruzado do polo entram uma vez.

O minorante \(H-\overline G\) é certificado por Cholesky deslocada ou congruência diádica. Para uma triangular inversível \(X\), se \(\delta I\preceq X^*(H-\overline G)X\) passou em Gershgorin dirigido, vale \(H-\overline G\succeq (\delta/\|X^*X\|)I\). Usamos a cota superior de soma de linhas e arredondamento diádico para baixo. Em \(E_{h,p}\oplus Q_{1050,p}\), \(T^{-2}\preceq T^{-1}/d_a\) e \(\|\overline G\|\) controla a norma da congruência triangular da eliminação. O JSON exporta pisos separados para Schur e forma física.

Os checkpoints guardam extremos diádicos dos termos antes da eliminação. Ao retomar, o programa confere a identidade do modelo e do SHA-256 aprovado e reconstrói o invólucro intervalar para fora. A autenticação vincula os bytes publicados. Os recintos continuam dependentes da montagem dirigida da prova.

## Quatro bandas na faixa intermediária

O [certificado da compressão](INTERMEDIATE_TAIL.md) fornece \(d_J>0\) e um platô \(\ell_J\) para \(T_J=Q_J W_p Q_J\). O mesmo cálculo dá
\[
T_J\succeq d_J I+K_{Q_J}^*(L(t)-\ell_J)_+ K_{Q_J}.
\]
De fato \(\alpha\ge L\), e a prova da compressão já paga o traço de \((\ell_J-\alpha)_+\) sem cobrar o excesso positivo. Usamos os limiares \(1280,1950,2600\) e os cortes \(1050,1562,2074\). A altura acumulada \(v_i\le L(s_i)-\ell_J\) é crescente por teste dirigido. Em cada degrau vale
\[
\|1_{[s_i,\infty)}K(f_{<i}+f_{\ge i})\|^2
\ \ge-\theta\|f_{<i}\|^2+[1-(1+1/\theta)g_i]\|f_{\ge i}\|^2,
\]
onde \(g_i\) é maiorante dirigido da concentração na parte baixa da frequência. A fórmula resulta da isometria de Fourier e de Young para as duas parcelas. Somar essa desigualdade com coeficientes \(v_i-v_{i-1}>0\) estabelece a cota das quatro bandas. O maior débito nas linhas entre \(J\) e 1049 fica local nessa primeira banda, preservando pisos maiores para as três bandas mais altas. [Pisos diádicos](FOUR_BANDS.json)
