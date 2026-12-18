# Remoção dirigida do primeiro termo de Bernoulli

Considere \(\epsilon(t)=\Re\psi(1/4+it/2)-\log(t/2)\).
Para \(t\ge1\), escreva \(z=1/4+it/2\) e use Binet na forma
\[
\psi(z)=\log z-\frac{1}{2z}-\frac{1}{12z^2}
 +2\int_0^\infty\frac{u^3\,du}{z^2(u^2+z^2)(e^{2\pi u}-1)}.
\]
Na faixa \(u\le t/4\), valem \(|z^2|\ge t^2/4\) e
\(|u^2+z^2|\ge t^2/8\). Como
\(\int_0^\infty u^3/(e^{2\pi u}-1)\,du=1/240\),
o débito é no máximo \(4/(15t^4)\).
Na faixa \(u\ge t/4\), valem \(|u^2+z^2|\ge t/4\) e
\((e^{2\pi u}-1)^{-1}\le(4/3)e^{-2\pi u}\).
Integrando a exponencial e usando \(\pi>3\) e
\(t^j e^{-\pi t/2}\le(j/4)^j\) para \(j=1,2,3,4\), obtém-se
\[
t^4\left|\text{resto de Binet}\right|
\le \frac4{15}+\frac{128}3\left(
  \frac1{384}+\frac{27}{64\cdot192}+\frac1{4\cdot144}+\frac1{4\cdot216}
\right)=\frac{7711}{12960}.
\]
A estimativa exponencial segue da maximização em \(t>0\) e de \(e>8/3\).

Se \(x=1/(4t^2)\), os termos
\(\Re\log z-\log(t/2)\), \(\Re(-1/(2z))\),
\(\Re(-1/(12z^2))\) são respectivamente
\(\tfrac12\log(1+x)\), \(-[2t^2(1+x)]^{-1}\),
\((1-x)/[3t^2(1+x)^2]\).
As aproximações \(1/(8t^2)\), \(-1/(2t^2)\) e \(1/(3t^2)\)
têm erros em módulo no máximo \(1/(64t^4)\), \(1/(8t^4)\) e
\(1/(4t^4)\). Logo
\[
\alpha(t)=\log(t/(2\pi))-\frac{1}{24t^2}+r(t),\qquad
|r(t)|\le\frac{25547}{25920t^4}\quad(t\ge1).
\]

O termo em \(t^{-2}\) tem matriz em banda **exata** na base física.
Para o modo normalizado \(e_n(x)=c_nP_n(x/a)\) com \(n\ge2\),
a dupla primitiva à esquerda é
\[
I^2e_n=\frac{a^2c_n}{2n+1}\left[
\frac{P_{n+2}-P_n}{2n+3}-\frac{P_n-P_{n-2}}{2n-1}
\right].
\]
A primitiva e sua primeira derivada se anulam nos dois extremos.
Após extensão por zero, a transformação de Fourier dá
\(K_p^* t^{-2} K_p e_n=-I^2 e_n\) pela isometria de \(K_p\).
Assim o termo \(-t^{-2}/24\) é incluído somente nas linhas
\(n,n\pm2\) ao calcular \(TX\). Toda a contribuição dele em \(C\)
desaparece para os modos de cabeça dos pilotos de seis e sete modos.

Para majorar \(\|M_rK_pQ\|\), na banda \([1,1000]\) usa-se a
concentração da V85 e \(|r|\le1\). Acima de 1000 usa-se
\(|r|\le(25547/25920)10^{-12}\) e Plancherel.
Em \(0<t\le1\), \(|\alpha(t)-\log(t/(2\pi))|\le10+|\log t|\)
por monotonicidade da digama real no semieixo vertical, de modo que
\(|r(t)|\le12/t^2\). Para \(n_0=2100+p\), a estimativa de Poisson
\(|j_n(at)|\le(at)^n/(2n+1)!!\) dá
\[
\sum_{n\ge n_0,\ n\equiv p\ (2)} |K_pe_n(t)|^2
\le 2c\,t^{2n_0},\qquad
c=\frac{2a(2n_0+1)}{\pi}\left(\frac{a^{n_0}}{(2n_0+1)!!}\right)^2.
\]
A razão dos majorantes na progressão de paridade é decrescente em
\(n\) e o código verifica que ela é inferior a \(1/2\). Logo o débito
quadrático nessa banda é no máximo \(288c/(2n_0-3)\).
O limite completo é inferior a \(10^{-12}\) nas duas paridades.
Essa norma de \(M_r K_pQ\) também controla o termo cruzado por adjunção.
