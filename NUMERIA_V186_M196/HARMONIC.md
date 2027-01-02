# M196 · Um resolvente comprimido calculado no espaço harmônico

A [rotina Arb](obstruction196.py) monta diretamente a forma física em
cossenos e senos. Não usa a matriz de Legendre, o operador minorante
nem a posição de zeros de zeta. Em cada paridade há dois resultados.

* Um vetor teste fornece um **teto** para o menor autovalor físico.
  Cholesky dá também um piso apenas na compressão harmônica.
* Para a faixa adjacente de largura $h=\exp(-48(L+1)^2)$ calculamos
  a norma de $R_K=J_K^*M_K^{-1}J_K$ em $L^2(0,h)$, onde $M_K$
  comprime o operador antigo e $J_K$ projeta a saída do cruzado
  $C=C_{L,h}$ nesse subespaço. A faixa de entrada inteira é mantida.
  Se $A_L$ tem piso positivo, o supremo variacional dá
  $0\preceq R_K\preceq C^*A_L^{-1}C$. Assim, o teto calculado para
  a compressão não limita superiormente a resposta do espaço inteiro.

A base inclui até $K=350$ ondas positivas, mais a constante no par,
total de 351 e 350 dimensões. Os extremos diádicos em
`obstruction196.audit()` têm precisão de saída de 128 bits
para os intervalos, com cálculo principal a 768 bits.

| $a=L/2$ | Paridade | Menor autovalor da compressão entre | $\|R_{K,p}\|/h$ entre |
|---|---:|---|---|
| 1,69 | par | $(5{,}5610700,5{,}5610701)10^{-147}$ | $(435853963,435853964)$ |
| 1,69 | ímpar | $(2{,}8924781,2{,}8924783)10^{-142}$ | $(33946,33947)$ |
| 1,71 | par | $(2{,}1571954,2{,}1571956)10^{-153}$ | $(484510354,484510355)$ |
| 1,71 | ímpar | $(1{,}1900084,1{,}1900085)10^{-148}$ | $(37088,37089)$ |
| 1,72 | par | $(1{,}0121851,1{,}0121852)10^{-156}$ | $(512025078,512025079)$ |
| 1,72 | ímpar | $(6{,}1745521,6{,}1745522)10^{-152}$ | $(38751,38752)$ |

Os intervalos do lado direito foram arredondados para fora.
O teste de Rayleigh é o extremo que fornece o teto físico da tabela
da esquerda. Em particular em 1,71 e 1,72 os pisos $2^{-484}$ no
par e $2^{-472}$ no ímpar da M195 em 1,68 são inviáveis. A última
diagonal da matriz em cada um dos seis setores é maior que 3.
Portanto os números de condição das compressões já são maiores que
3 dividido pelos respectivos tetos de Rayleigh.

A norma conjunta usa $R_{K,0}+R_{K,1}$ sobre a **mesma** entrada de
faixa. Após divisão por $h$, obtêm-se os recintos abertos
$(435887909,435887910)$, $(484547442,484547443)$ e
$(512063829,512063830)$, na ordem das três semilarguras.
Essa avaliação conserva a orientação relativa das duas respostas.

## 1. Montagem sem integração oscilatória em alta frequência

Use as convenções de [M195, §1](../NUMERIA_V186_M195/RESOLVENT.md).
Sobre $0<x<L$, escreva $s=L-x$ e $\omega_j=2\pi j/L$.
As funções ortonormais são
$$
 f_{j,0}(L-s)=r_j\cos(\omega_j s),\quad
 f_{j,1}(L-s)=-r_j\sin(\omega_j s),\quad
 r_j=\sqrt{(1+\mathbf1_{j>0})/L},
$$
usando $0\le j\le K$ no par e $1\le j\le K$ no ímpar.
São de variação limitada após extensão por zero. Pertencem ao
domínio do operador, pois o custo em norma $L^2$ das diferenças de
translação por $s$ é $O(\sqrt{s})$ junto a zero, integrável contra
$G(s)ds$. Denote por $U$ a síntese, $M=U^*A_L U$ e $J=U^*C$.
Aqui §1 calcula $M$ e §2 calcula $J$.

Use $d=\log q$, $\kappa_d=\log p/\sqrt q$ para cada potência
prima $q=p^k$ com $d<L$. Verificamos que $L+h<\log32$, e que
todo $d$ das potências até 31 é menor que $L$ ou maior que $L+h$.
Não há contato parcial nesses três ensaios.
Escreva $\alpha_0=\psi(1/4)-\log\pi$ e, para $t=\omega_j$,
$$
\begin{aligned}
 S_j &=\int_0^L G(s)\sin(ts)\,ds+\sum_d\kappa_d\sin(td),\\
 D_j &=\alpha_0+2\int_0^L G(s)[1-(1-s/L)\cos(ts)]\,ds
         +2\int_L^\infty G(s)\,ds
         -2\sum_d\kappa_d(1-d/L)\cos(td),\\
 B_j &=\int_0^L G(s)(1-\cos(ts))\,ds+\int_L^\infty G(s)\,ds
        -\log2-\pi/4-\sum_d\kappa_d\cos(td).
\end{aligned}                                                \tag{1}
$$
Antes do polo, a matriz nas ondas complexas
$e^{i\omega_j(x-L)}/\sqrt L$ tem diagonal $D_j$ e entradas
$(S_j-S_i)/(\pi(j-i))$ se $j\ne i$.
De fato, o par de translações de tamanho $s\in(0,L)$ tem
entrada $2(\sin(\omega_i s)-\sin(\omega_j s))/
[L(\omega_j-\omega_i)]$ fora da diagonal por integração de
exponenciais nos dois intervalos de interseção. Na diagonal a
entrada é $2(1-s/L)\cos(\omega_j s)$. A forma subtrai tais
translações, com a compensação $2I$ no termo de saltos.
Assim, para $j\ge i>0$, no setor $p$ acrescentamos ao elemento de
índices $i,j$ antes do polo
$$
 (-1)^p \frac{S_j+S_i}{\pi(j+i)}
$$
pela combinação das ondas opostas. Se $i=0<j$ multiplicamos o
elemento original por $\sqrt2$ e se $i=j=0$ fica $D_0$.
O polo acrescenta $2(-1)^p V_i V_j$, onde
$$
 V_j=\int_0^L e^{(x-L/2)/2} f_{j,p}(x)\,dx
 =\frac{2\sinh(L/4) r_j}{1/4+\omega_j^2}
   \begin{cases}1/2,&p=0,\\ -\omega_j,&p=1.\end{cases}
$$

Para avaliar (1), ponha $z=1/4+it/2$, $b_m=2m+1/2$,
$E_m=e^{-b_mL}$ e $D_m'=b_m^2+t^2$.
A série de $G$ em exponenciais e a expansão da digama dão
$$
\begin{aligned}
 \int_0^L G(s)\sin(ts)\,ds
   &=\tfrac12\Im\psi(z)-\sum_{m\ge0} E_m t/D_m',\\
 D_j&=\Re\psi(z)-\log\pi+
 \frac2L\left(\tfrac14\Re\psi'(z)
    -\sum_{m\ge0}E_m(b_m^2-t^2)/(D_m')^2\right)
    -2\sum_d\kappa_d(1-d/L)\cos(td),\\
 B_j&=\tfrac12(\Re\psi(z)-\psi(1/4))+
       \sum_{m\ge0}E_m b_m/D_m'
       -\log2-\pi/4-\sum_d\kappa_d\cos(td).
\end{aligned}
$$
Usa-se $e^{itL}=1$ nas integrais de $L$ a infinito. Por exemplo
$\int_L^\infty s e^{-b_ms}\cos(ts)ds
=E_m[Lb_m/D_m'+(b_m^2-t^2)/(D_m')^2]$, com cancelamento do
primeiro termo na expressão da diagonal.
Para $m\ge99$ os três coeficientes de $E_m$ nas somas têm
módulo menor que 1. A soma geométrica do resto é menor que
$2^{-800}$, debitado como raio em cada uma antes do escalamento.
O programa confere as três primeiras frequências, inclusive zero,
por quadratura Acb separada a 192 bits nas fórmulas integrais.
O fator $sG(s)=e^{s/2}/(2\operatorname{sinc}(is))$ remove
a singularidade na origem.

## 2. Cruzado adjacente e duas colunas de borda

Para $0<v<h$ e $f=f_{j,p}$,
$$
 (C^* f)(v)=\int_0^L\!\!
 [2\cosh((s+v)/2)-G(s+v)] f(L-s)\,ds
 -\sum_d\kappa_d f(L-d+v).
$$
No cruzado aparece uma orientação e o adjunto contém a outra.
Por (1) a expressão admite
$$
 (C^* f)(v)=a_j\log v+b_j+\varepsilon_j(v),\qquad
 |\varepsilon_j(v)|\le65536 h(1+\log(1/h)),                   \tag{2}
$$
com
$$
 \begin{aligned}
 (a_j,b_j)&=(r_j/2,\ r_j B_j+2\cosh(L/4)V_j) &&(p=0),\\
 (a_j,b_j)&=(0,\ r_j S_j-2\sinh(L/4)V_j) &&(p=1).
 \end{aligned}
$$
De fato, $\int_v^\infty G(s)\,ds
=\operatorname{atanh}(e^{-v/2})+\arctan(e^{-v/2})$ tem parte
principal $-\tfrac12\log v+\log2+\pi/4$. A mudança $s+v=u$ na
parcela de $G$ deixa a fase $f(L-u+v)$, que trocamos por $f(L-u)$
apenas em $[v,L]$. O erro custa no máximo
$700v\int_v^L G(u)\,du$, pois $|f|\le1$ e $|\omega_j|<700$.
Na parte constante, o erro da primitiva no extremo $v$ custa no
máximo $v$ por $|G(u)-1/(2u)|\le1$. Na diferença com a constante,
o trecho faltante $[0,v]$ custa no máximo $700v(1/2+v/2)$.
O trecho $[L,L+v]$ custa menos que $2v$.
A variação do polo custa menos que $16v$ pelo limite de sua
derivada no retângulo. Nas translações o custo é menor que
$16\cdot700v$. Juntando tudo com
$\int_v^L G(u)\,du\le L+\tfrac12\log(L/v)$ e a monotonicidade
de $v(1+\log(1/v))$ para $v<1$, segue (2).

As funções $h^{-1/2}$ e $h^{-1/2}(1+\log(v/h))$ são ortonormais
em $L^2(0,h)$ por integração elementar. Denote por $P$ a análise
nessas duas coordenadas. Portanto
$$
 h^{-1/2}J=ZP+E,\qquad
 Z_{j,:}=(b_j+(\log h-1)a_j,\ a_j),\qquad
 \|E\|\le e_0=\sqrt{\dim M}\,65536h(1+\log(1/h)).
$$
Esta aproximação de posto dois é acompanhada de um erro válido
em toda a faixa infinita de funções de entrada.

## 3. Certificação ponderada de norma

Começamos a iteração inversa com a primeira coordenada, executamos
duas soluções centrais e normalizamos pela componente inicial.
O quociente $q=x^*Mx/\|x\|^2$ é avaliado na matriz intervalar
com $x$ diádico. Use $m=2^{-32}\operatorname{mid}(q)$ e
$\ell=\operatorname{mid}(q)-2m$.
O teste propõe um fator diádico triangular superior $D$ por
Cholesky em ordem inversa. Verificam-se todas as entradas de
$M-DD^*-(\ell+m)I$ e exige-se soma absoluta máxima por linha
menor que $m$. Assim $M\succeq\ell I$, sem presumir êxito
da solução central. A norma do erro de Gram é menor que
$1{,}18\cdot10^{-219}$ nos seis casos.

Outra solução central produz o ponto diádico $X$ de duas colunas.
Com $r=Z-MX$ e $H=X^* Z+Z^* X-X^* M X$,
$$
 Z^*M^{-1} Z=H+r^*M^{-1}r,\qquad
 H\preceq Z^*M^{-1} Z\preceq H+\frac{\|r\|_F^2}{\ell}I.
$$
A identidade segue expandindo o único quadrado residual.
Como $PP^*=I$, $\|M^{-1/2}ZP\|^2=\lambda_{\max}(Z^*M^{-1}Z)$.
Calcule $\nu=\lambda_{\max}(H)$ pela fórmula quadrática, com
$\nu>0$ verificado em bolas. Denote o débito residual acima por
$d$ e $e=e_0/\sqrt\ell$. Pela desigualdade triangular e sua
recíproca, verificando $e<\sqrt\nu$,
$$
 (\sqrt\nu-e)^2\ \le\ \|R_K\|/h\
             \le\ (\sqrt{\nu+d}+e)^2.                        \tag{3}
$$
No caso conjunto, some primeiro os dois Grams $H$, some os débitos
$d$ e combine os erros por $e^2=e_{\rm par}^2+e_{\rm ímpar}^2$.
Isto avalia a resposta das duas paridades no mesmo teste de faixa.
A perda escalar incide aqui só no resíduo e no erro de borda.
O débito $d$ fica abaixo de $10^{-118}$ e $e$ abaixo de $10^{-307}$
em todas as aplicações.

Para comparar, qualquer estimativa escalar que use apenas
$\|J\|^2/\lambda_{\min}(M)$ é pelo menos
$h(|Z_{1,1}|-e_0)^2/q$, tomando o primeiro elemento em indexação
a partir de um. A rotina exige que essa última expressão seja
maior que $10^{130}$ vezes o extremo superior de (3) multiplicado
por $h$, em cada setor. O ganho é do controle na imagem efetiva.
O método não transfere essa razão à cauda do operador físico.
