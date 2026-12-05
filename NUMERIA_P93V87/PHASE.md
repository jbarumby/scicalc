# Cota de fase dirigida para a largura de 23

O verificador usa a meia-largura racional fixada na V85 e verifica $1567/1000<a<196/125$. A V81 exigia $a<3/2$. A desigualdade trigonométrica realmente usa $3/2$ como limite **da fase reduzida na tabela**, com $3/2<\pi/2$. A nova validação conserva esse limite e verifica separadamente a faixa de largura e o orçamento de inteiros. Os módulos históricos permanecem no repositório. [Implementação V87](phase.py)

## Fase reduzida e tabela

Para $x\in[d,d+2]/16$, $d\ge1$, o centro de $x$ é $(2d+2)/32$. Escreva $S=2^{36}$, $A=\lfloor aS/32\rfloor$ e $e_A=\lceil aS/32\rceil-A$. Arb encerra $S\pi$. A partir dos extremos dirigidos, obtemos $P\le S\pi\le P+e_P$ com $P=215888603272$, $e_P=1$ na reprodução. Para $z=(2d+2)A$ escolha $q=\lfloor(z+\lfloor P/2\rfloor)/P\rfloor$. A periodicidade de $|\sin|$ vale para qualquer inteiro $q$. Somando o erro da largura, da constante $\pi$ e do deslocamento em relação ao centro dá

$$
S|ax-q\pi|\le |z-qP|+(2d+2)e_A+qe_P+2(A+e_A)=R.
$$

A malha da tabela tem passo $1/1024$. Para $j=\lceil1024R/S\rceil$ com $j/1024\le3/2$, a monotonicidade do seno e a série alternada dão $|\sin(ax)|\le j/1024-(j/1024)^3/6+(j/1024)^5/120$. A tabela arredonda para cima em unidades $2^{-20}$, usando também a cota 1. Entradas acima de $3/2$ usam 1, inclusive o último índice para raios além da tabela. Finalmente, dividir pelo menor $x=d/16$ produz a cota inteira, com arredondamento para cima. [Testes independentes](test_phase.py)

## Aritmética inteira e norma entre blocos

Com $M\le16\cdot21\,000,000$ como maior extremo em unidades de $1/16$, o código verifica $1\le d\le2M$. Antes da conversão vetorizada, calcula em inteiros de precisão arbitrária tetos para o centro, $z+\lfloor P/2\rfloor$, $qP$, o raio, o numerador da divisão da tabela e o raio com arredondamento de índice. A escolha de $q$ implica $|z-qP|\le\lceil P/2\rceil$. Os dois termos em sua subtração cabem em `int64` e o valor absoluto nunca recebe $-2^{63}$. Na largura exata, o teto de $z+\lfloor P/2\rfloor$ em toda a faixa é $4524860072309724192<2^{63}$. A última célula listada termina em $206797455/16$, e seu teto é $2784909410718514152$.

Cada entrada usa a soma de cotas da diferença $t-u$ e da reflexão $t+u$. Essa soma é uma cota para ambos os sinais do núcleo, em unidades $1/(2^{20}\pi)$. Para célula com massa $m$, usa-se $b=\lceil m2^{20}\rceil$. A guarda $b<2^{38}$ garante que $(2^{24}-1)b+2^{24}-1$ cabe em 62 bits. Para a soma de cotas $k$, primeiro calcula-se $U=k^2 b_i$ sob a guarda de produto e depois a divisão dirigida

$$
\left\lceil\frac{U b_j}{2^{24}}\right\rceil
=\left\lfloor\frac{U}{2^{24}}\right\rfloor b_j
+\left\lceil\frac{(U\bmod 2^{24})b_j}{2^{24}}\right\rceil.
$$

O teste por bloco verifica previamente que o teto de cada par multiplicado pelo quadrado da dimensão máxima cabe em `int64`. Os somandos são não negativos, de modo que todas as somas parciais também cabem. A soma majoriza a norma Hilbert–Schmidt ao quadrado em unidades $1/(2^{56}\pi^2)$. A raiz inteira para cima e $333/106<\pi$ dão a cota final em unidades $1/(2^{28}(333/106))$. As testemunhas de teste comparam a tabela inteira com Arb, exercitam fases extremas e próximas de múltiplos de $\pi$, e verificam três pares de blocos por integração em sub-retângulos intervalares, nas duas paridades.
