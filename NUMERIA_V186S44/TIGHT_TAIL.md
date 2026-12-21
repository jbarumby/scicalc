# Compressão no índice 543 com âncoras cilíndricas individuais

O corte de acoplamento histórico permanece \(N=1050\). Neste
teste independente, o primeiro grau é \(2J+p\) com \(J=543\)
e paridade \(p\). Usamos o débito espacial autenticado e o resto
de polo da [prova intermediária](INTERMEDIATE_TAIL.md).

## Resto aquém da frequência \(r\)

Em \([s,r]\) usamos diretamente a derivada da digama para limitar
a perda relativa ao valor do platô. Da série de frações parciais,
\[
\alpha'(t)=\frac{t}{2}\sum_{k\ge0}
\frac{k+1/4}{((k+1/4)^2+t^2/4)^2}.
\]
A derivação termo a termo vale por convergência uniforme em
compactos. Ponha \(B=s/2>0\) e \(f(x)=x/(x^2+B^2)^2\).
Para cada intervalo \([k,k+1]\), o valor em \(k+1/4\) é
limitado pela integral mais a variação total naquele intervalo.
A integral global de \(f\) é \(1/(2B^2)\). A função cresce até
\(B/\sqrt{3}\) e decresce daí até zero, logo sua variação total
é \(9/(8\sqrt{3}B^3)\). Com \(s\le t\le r\), segue
\[
\alpha'(t)\le D_{s,r}:=
\frac r2\left(\frac1{2B^2}+\frac9{8\sqrt{3}B^3}\right).
\]
Para o platô dirigido \(\ell\le\alpha(r)\), a perda
\((\ell-\alpha(t))_+\) está majorada por \(D_{s,r}(r-t)\)
em \([s,r]\), por \(\ell-\underline\alpha(0)\) em \([0,s]\)
e por zero acima de \(r\).

## Traço com âncoras separadas

Seja \(X\ge ar\) o extremo superior Arb com \(X<2J+p\).
Para cada um dos 16 primeiros graus
\(n=2(J+k)+p\), \(0\le k<16\), o verificador usa a
recorrência de razões de Bessel da S31 e uma âncora cilíndrica
avaliada em \(X\) a 4608 bits. O limite inferior para a derivada
logarítmica de \(j_n(x)\) é
\(\sigma_n=n/X-q_n>0\), onde \(q_n<1\) é um teto dirigido da
razão \(j_{n+1}(x)/j_n(x)\) para \(x\le X\). De fato,
\(j'_n(x)/j_n(x)=n/x-j_{n+1}(x)/j_n(x)\). Assim
\[
\frac{2a(2n+1)}{\pi}j_n(at)^2
\le M_n\lambda_n e^{-\lambda_n(r-t)},\qquad
M_n=\frac{(2n+1)|j_n(X)|^2}{\pi\sigma_n},\quad
\lambda_n=2a\sigma_n,\qquad 0<t\le r.
\]
Os graus seguintes usam o envelope agrupado da S31 a partir de
\(J+16\). Cada par \((M_n,\lambda_n)\), ou o par agrupado,
contribui com a integral dirigida
\[
M_n\left[
(\ell-\underline\alpha(0))e^{-\lambda_n(r-s)}
(1-e^{-\lambda_n s})
+\frac{D_{s,r}}{\lambda_n}\{1-(1+\lambda_n(r-s))e^{-\lambda_n(r-s)}\}
\right].
\]
A soma limita o traço da perda espectral. O piso físico soma a
reserva do platô \(\ell-c\), o negativo desse traço e o negativo
do débito de polo quando aplicável.

## Resultado dirigido

A pesquisa testa oito deslocamentos até o ponto de retorno e seis
comprimentos racionais da banda final. O melhor candidato ímpar
usa \(r=44373/64\), \(s=40277/64\) e dá piso
\(0{,}00056484\) para \(Q_{543}\). No par, o melhor minorante
desta busca é negativo, com valor aproximado \(-0{,}00035804\),
apesar de uma reserva positiva do platô de cerca de \(0{,}00018427\).
O teste no par fica inconclusivo, pois a majorante integrada do
traço é maior que a reserva. O menor \(J\) certificado nas duas
paridades permanece 544. Acoplamento, ponte S30, L2, L3 e RH
continuam em aberto.

[Código reproduzível](tight_tail.py) · [Extremos diádicos](TIGHT_TAIL.json)
