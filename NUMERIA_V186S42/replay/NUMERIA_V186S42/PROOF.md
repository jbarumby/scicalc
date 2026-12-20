# V186S42 — Correlações exatas e progressão de Schur até 32 modos

## Convolução inteira para a correlação de contato

Os modos, a largura racional histórica e o corte $N=1050$ por
paridade são os da S41. Para $0\le y\le2$, o bloco espacial usa
$$
R_{mn}(y)=\int_{y-1}^{1}P_m(x-y)P_n(x)\,dx .
$$
Para calculá-lo, ponha $d=2-y$ e $s=x-y+1$. Pela fórmula de
Rodrigues ou pela expansão hipergeométrica finita,
$$
P_n(1-z)=\sum_{i=0}^n
\frac{b_{n,i}}{2^i i!}z^i,\qquad
b_{n,i}=(-1)^i\binom ni (n+1)(n+2)\cdots(n+i).
$$
O produto vazio vale um. Como $P_m(s-1)=(-1)^mP_m(1-s)$,
cada produto de Taylor é integrado pela identidade de beta
$$
\int_0^d s^i(d-s)^j\,ds=\frac{i!j!}{(i+j+1)!}d^{i+j+1}.
$$
Se $B_r(z)=\sum_i b_{r,i}z^i$, segue exatamente
$$
R_{mn}(y)=(-1)^m\sum_k[z^k](B_m B_n)
\,\frac{(2-y)^{k+1}}{2^k(k+1)!}.
$$
Assim a construção faz uma convolução FLINT em
$\mathbb{Z}[z]$, uma divisão racional por coeficiente e
uma composição afim racional. A prova vale para todos os
graus inteiros não negativos. Os controles comparam cada
coeficiente com a expansão anterior, inclusive em graus
altos, e verificam ortogonalidade em $y=0$ e contato nulo em $y=2$.

## Certificação física no mesmo operador

A montagem da cabeça $H$ conserva a digama, os polos e os
deslocamentos com as fases e a normalização da S41. No termo
arquimediano, $R_{mn}(0)=2\delta_{mn}/(2m+1)$ cancela o
quociente na origem antes da integração dirigida. A mesma
correlação exata é usada nas parcelas primas, com os suportes
de contato da janela histórica. As translações de 23 entram
uma vez. O domínio de forma e a identificação com a fórmula
explícita são os da S37.

A cota de $C^*T^{-1}C$ conserva a soma oscilatória em
1024 linhas da cauda, a majorante de Hankel com termos
cruzados e o resto direcional da S41. Usa-se posto 10 no
majorante logarítmico e a correção da digama até ordem 12.
A faixa de graus de cada potência inversa fica separada da
cabeça candidata pelo corte Legendre. A prova de S41 para o
complemento infinito permanece aplicável. Foram testados
quatro pesos de Young predeterminados. Cada sucesso exige
Cholesky Arb de $H-G-\sigma I$ para o deslocamento positivo
diádico efetivamente publicado. O pré-condicionador diádico
adicional de ordem 32 passa por Gershgorin dirigido em
congruência. Os quocientes de direções críticas referem-se
ao minorante de Schur avaliado nessas direções.

As duas paridades reproduziram os pisos de 16 modos da
S41. Os prefixos de 20, 24, 28 e 32 também fecharam. As
coordenadas até 1050 que ficam entre esses pilotos e a
cauda continuam fora da certificação. A S42 usa Arb a 768
bits para a montagem principal e precisões adaptativas até
6144 bits para as primitivas espaciais.

[Certificados diádicos](SCHUR_PROGRESS.json) ·
[Prova publicada da S41](https://github.com/jbarumby/scicalc/tree/b4a40e0668c76b93ca82349c0ff4ed1da9c7ed38/NUMERIA_V186S41/replay/NUMERIA_V186S41)
