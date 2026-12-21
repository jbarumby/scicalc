# Coercividade das compressões físicas intermediárias

Mantemos \(N=1050\) por paridade na decomposição histórica. Para
um ensaio separado com \(J\le N\), seja \(Q_J\) o complemento dos
primeiros \(J\) modos de Legendre da paridade. A forma física,
a largura racional \(a\), a transformada isométrica de Fourier
\(K_p\) e as normalizações são as da S37.

## Rechecagem do débito espacial

O verificador autentica o manifesto da S37, seus membros, o SHA-256
de HYBRID.json e a largura no preparo V97. Usa os 4.096 pesos
inteiros positivos registrados. Para os 26 deslocamentos, recalcula
com Arb o deslocamento inteiro, o limiar fracionário e a ordem
estrita dos limiares. Em seguida, soma com inteiros cada linha
nos intervalos entre os limiares e confere exatamente todos os
máximos armazenados. A divisão pelo peso de referência e pela
escala \(2^{48}\) reconstrói a fração de Schur \(c\).

O teste verifica
\(\big|\sum_q \kappa_q\langle f,(S_{\log q}+S_{-\log q})f\rangle\big|
\le c\|f\|^2\) na janela. Assim \(c\simeq4{,}70251754\) já inclui
o termo de borda em \(q=23\). O ensaio usa as translações físicas
e o multiplicador arquimediano, com uma única cobrança aritmética.

## Débito espectral dirigido

Ponha
\(\alpha(t)=\Re\psi(1/4+it/2)-\log\pi\) e
\(L(t)=\log(t/(2\pi))-2/t^2-1/(3t)\) para \(t>0\).
Binet dá \(\alpha\ge L\), e a série de frações parciais da digama
dá que \(\alpha\) cresce em \(t\ge0\). A função \(L\) também cresce
e \(L'(t)=1/t+4/t^3+1/(3t^2)\) decresce.

Escolha \(0<s<r<(2J+p)/a\), e extremos dirigidos
\(\ell\le\alpha(r)\), \(b\le L(r)\),
\(\underline\alpha_0\le\alpha(0)\), com \(\ell\) calculado por
digama Arb. Ponha \(\Delta=r-s\) e \(g=(\ell-b)_+\).
A parte negativa da diferença entre o multiplicador e o platô
\(\ell\) satisfaz
\[
(\ell-\alpha(t))_+\le
\begin{cases}
\ell-\underline\alpha_0,&0\le t\le s,\\
g+L'(s)(r-t),&s\le t\le r,\\
0,&t\ge r.
\end{cases}
\]
Na primeira linha os parâmetros escolhidos dão
\(\ell\ge\underline\alpha_0\). Na segunda linha,
\(\ell-\alpha(t)\le\ell-b+L(r)-L(t)\) permite usar o resto linear
exato de Binet. A terceira linha usa monotonicidade da digama.

A recorrência evanescente V85/S31 usada na S37 dá
\(\rho_{p,J}(t)\le M\lambda e^{-\lambda(r-t)}\) em \([0,r]\) para
a diagonal espectral de \(K_pQ_JK_p^*\). O primeiro grau é
\(2J+p\). A condição \(ar<2J+p\) assegura a faixa da recorrência.
O código de envelope usa 4.608 bits para a âncora cilíndrica
de Bessel e a precisão indicada no certificado para as outras
operações. Com \(E=e^{-\lambda\Delta}\), a integral do produto
da densidade pelo resto tem a majorante
\[
D=M\left[
(\ell-\underline\alpha_0)E(1-e^{-\lambda s})
+g(1-E)
+\frac{L'(s)}{\lambda}\{1-(1+\lambda\Delta)E\}
\right].
\]
Ela controla a norma da parte negativa da compressão por positividade
e pelo traço. A suficiência dessa majorante não exige amostrar
autovalores de uma discretização.

## Polo, busca e escopo

Na paridade par o polo é positivo e sua eliminação dá minorante.
Na ímpar, \(Q_J\) anula a projeção do Taylor de \(e^{x/2}\)
até grau \(2J-1\). Por Cauchy–Schwarz, a perda é no máximo
\[
d_{\mathrm{polo},J}=
4ae^a\,\frac{(a/2)^{4J}}{((2J)!)^2}.
\]
Portanto a forma restrita a \(Q_J\) é minorada por
\(\ell-c-D-d_{\mathrm{polo},J}\) no ímpar e por \(\ell-c-D\) no par.

A busca usa \(r=\lfloor8((2J+p)/a-u)\rfloor/8\) com os \(u>0\)
racionais registrados, e \(s=r-v\) para os cinco comprimentos
inteiros registrados. Cada candidato usa extremos dirigidos.
Nas faixas em que o teste é inconclusivo, o JSON distingue o
melhor minorante dessa grade da cota superior
\(\alpha((2J+p)/a)-c\) da reserva escalar, antes de qualquer
perda do traço ou do polo. A segunda cota exclui um piso positivo
por esse método se for não positiva.

A tabela registra os valores dirigidos da grade de 384 bits.

| \(J\) | Piso no par | Piso no ímpar |
| ---: | ---: | ---: |
| 1050 | 0,65854 | 0,65901 |
| 600 | 0,098540 | 0,099373 |
| 550 | 0,011460 | 0,012369 |
| 546 | 0,0041535 | 0,0050683 |
| 545 | 0,0023201 | 0,0032374 |
| 544 | 0,00048158 | 0,0014015 |

O menor \(J\) certificado na grade em ambas as paridades foi
544. Em \(J=543\) o teste fica inconclusivo. Em \(J=542\)
a reserva escalar acima, no limite da faixa evanescente, tem
limites superiores negativos de \(-0{,}0016211\) e
\(-0{,}00069904\). Essa última verificação caracteriza a
obstrução para o débito espacial e o envelope atuais.

A aplicação à faixa finita \(J\le j<1050\) segue por restrição
da compressão a um subespaço. Os cruzados entre a cabeça e a
compressão e a ponte com S30 exigem verificação independente.
Os indicadores de fechamento do Schur total, L2, L3 e RH
permanecem falsos.

[Recintos e pesos verificados](INTERMEDIATE_TAIL.json) ·
[Verificador](intermediate_tail.py) ·
[Base matemática S37](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip)
