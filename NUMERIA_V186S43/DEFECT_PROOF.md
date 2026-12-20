# Defeitos das potências comprimidas na cauda de Legendre

Fixe a largura racional $a$ da S37 e a paridade $p\in\{0,1\}$. Denote por $e_n=\sqrt{(2n+1)/(2a)}P_n(x/a)$ a base ortonormal em $[-a,a]$, por $K$ a isometria de Fourier da paridade e por $Q$ a projeção sobre $n\ge n_0=2N+p$, com $n\equiv p\pmod 2$. Aqui $N=1050$. O multiplicador $M$ tem símbolo $t^{-2}$ em $L^2(0,\infty;dt)$. A convenção de Fourier da S37 dá

\[
(K e_n)(t)=(-1)^{(n-p)/2}\sqrt{2a(2n+1)/\pi}\,j_n(at).
\]

## Domínios e identidade de compressão

Qualquer isometria $K$ e multiplicador autoadjunto $M$ dão a identidade de formas

\[
\langle MKf,MKg\rangle-\langle K^*MKf,K^*MKg\rangle
=\langle (I-KK^*)MKf,(I-KK^*)MKg\rangle
\]

para $Kf,Kg\in\mathcal D(M)$. Ela resulta da decomposição ortogonal de $MKf$. A igualdade de operadores em $f$ exige ainda $Kf\in\mathcal D(M^2)$ e $KK^*MKf\in\mathcal D(M)$, condições que permitem escrever os dois produtos. Para a cauda deve-se aplicar a identidade a $K|_{QH}$, cuja projeção de imagem é $KQK^*$. A identidade de formas por si só admite posto arbitrário.

Seja $If(x)=\int_{-a}^x f(u)\,du$ a primitiva de Volterra no intervalo. Para $n\ge 2r$,

\[
I^{2r}e_n(x)=\int_{-a}^x \frac{(x-u)^{2r-1}}{(2r-1)!}\,e_n(u)\,du.
\]

A primitiva e suas derivadas até a ordem $2r-1$ anulam-se na extremidade esquerda por construção. Anulam-se também na direita pela ortogonalidade de $P_n$ a todos os polinômios de grau menor que $n$. A extensão por zero tem derivada distribucional de ordem $2r$ igual à extensão por zero de $e_n$. A primitiva preserva a paridade por unicidade da solução com dados nulos nas duas extremidades. A transformada de Fourier fornece $M^rK e_n=(-1)^rK I^{2r}e_n$. Em particular, cada função pertence ao domínio de $M^r$. A condição também se verifica diretamente em $t=0$ pelo comportamento $j_n(at)\sim (at)^n/(2n+1)!!$. Em infinito vale $j_n(at)=O_n(t^{-1})$.

Por Young, $\|I^k\|\le (2a)^k/k!$. A identidade estende-se ao espaço $QH$ inteiro por densidade dos polinômios desse espaço e fechamento de $M^r$, sempre que $2r\le n_0$. Para $A=-I^2$ resulta

\[
 B_r=QK^* M^r KQ=Q A^rQ,\qquad B_1=QAQ.
\]

São operadores limitados no espaço da cauda. $B_r$ é positivo e autoadjunto. Para $r=2$ e $N\ge2$, os modos externos alcançados em um passo também têm grau $\ge2$, de modo que todas as composições da identidade de compressão estão definidas sobre $QH$. A parte de $MKQ$ ortogonal à imagem inteira de $K$ é nula. O eventual defeito vem da retirada das direções em $I-Q$.

## Recorrência e posto um

Integrando duas vezes $(P_{n+1}-P_{n-1})/(2n+1)$ e usando as condições nas extremidades, obtém-se para $n\ge2$

\[
 A P_n(x/a)= -\frac{a^2 P_{n-2}(x/a)}{(2n-1)(2n+1)}
 +\frac{2a^2 P_n(x/a)}{(2n-1)(2n+3)}
 -\frac{a^2 P_{n+2}(x/a)}{(2n+1)(2n+3)}.
\]

Aplicar duas vezes $(2n+1)j_n(z)/z=j_{n-1}(z)+j_{n+1}(z)$ reproduz as três entradas após a normalização e a mudança de fase $(-1)^{(n-p)/2}$. O verificador confirma também ambas as representações em Arb, com frequências positivas racionais.

Pela banda tridiagonal, $(I-Q)AQ$ é o operador exterior $c_{n_0}\,e_{n_0-2}e_{n_0}^*$, com

\[
c_{n_0}=-\frac{a^2}{(2n_0-1)\sqrt{(2n_0-3)(2n_0+1)}}.
\]

A identidade de compressão dá $B_2-B_1^2=c_{n_0}^2 e_{n_0}e_{n_0}^*$. Na cauda o vetor gerador é $c_{n_0}e_{n_0}$, com autovalor e norma do operador iguais a

\[
 c_{n_0}^2=\frac{a^4}{(2n_0-1)^2(2n_0-3)(2n_0+1)}.
\]

A norma de $(I-Q)AQ$ é $|c_{n_0}|$. A norma do defeito diminui estritamente com $N$ e é assintótica a $a^4/(256 N^4)$ em cada paridade. Para $N=1050$ vale aproximadamente $1{,}9432140110642\cdot10^{-14}$ no setor par e $1{,}93951617342214\cdot10^{-14}$ no ímpar. O JSON contém as frações exatas e recintos dirigidos.

Para o Casimir $\Lambda e_n=n(n+1)e_n$, o defeito comuta com $\Lambda|_{QH}$, inclusive no domínio do operador diagonal. Escrevendo $\lambda_n=n(n+1)$, o denominador é $(4\lambda_{n_0-1}+1)(4\lambda_{n_0-1}-3)$. Na banda superior da matriz de $A$ vale $[\Lambda,A]_{n+2,n}=-2a^2/\sqrt{(2n+1)(2n+5)}$ no núcleo de polinômios de graus $\ge2$. A outra banda tem os sinais opostos por transposição.

## Potências superiores

Para $2\le r\le N$, escreva $D_r=B_r-B_1^r$. Índices $i,j\ge0$ da cauda representam graus $n_0+2i,n_0+2j$. A entrada $(D_r)_{ij}$ soma os caminhos de $r$ passos de $j$ a $i$ que passam pelo índice $-1$ ou abaixo. Um passo muda o índice em $-1,0,1$. As colunas usadas pela recorrência têm grau $\ge n_0-2(r-1)\ge2$. Um caminho omitido tem pelo menos $i+j+2$ passos. Consequentemente, $D_r$ só tem entradas nos primeiros $r-1$ modos e com $i+j\le r-2$.

Na antidiagonal $i+j=r-2$ há um único caminho, que desce de $j$ a $-1$ e sobe a $i$. O produto de entradas fora da diagonal é diferente de zero. Ao inverter a ordem das colunas, o bloco vira uma matriz triangular de diagonal não nula. Assim $\mathrm{rank}(D_r)=r-1$. Para $r\ge3$ a compressão aos índices $0,r-2$ é auto-adjunta e tem determinante $-|D_{0,r-2}|^2<0$ porque $D_{r-2,r-2}=0$. O defeito é indefinido e seu coeficiente entre dois autovalores distintos também impede comutação com o Casimir.

Uma cota uniforme simples usa $n_{\min}=n_0-2(r-1)$. Os caminhos de comprimento $r$ com ambas as extremidades no bloco de suporte ficam na faixa $[n_{\min},n_0+4r-4]$. Cada linha da restrição simétrica de $A$ a essa faixa tem soma de módulos limitada por $4a^2/(2n_{\min}-1)^2$, pois há duas entradas fora da diagonal e uma diagonal limitada pelo dobro. O mesmo vale na faixa com barreira em $n_0$. Tomar as potências das duas restrições e comprimí-las ao bloco de suporte dá

\[
 \|D_r\|\le 2\left(\frac{4a^2}{(2n_{\min}-1)^2}\right)^r.
\]

Isso prova a ordem $O_{a,r}(N^{-2r})$ para $r$ fixo. O teste racional compara a matriz obtida por caminhadas com multiplicação direta em dimensão finita e valida a antidiagonal em ambas as paridades.

## Consequência para o complemento de Schur

Para o termo em $t^{-4}$ da expansão de digama discutida na S41, o coeficiente é $-7/960$. Substituir $B_1^2$ pela compressão correta $B_2$ nessa parcela altera o bloco da cauda por $\alpha e_{n_0}e_{n_0}^*$, com $\alpha=-(7/960)c_{n_0}^2$. O débito exato é negativo nas duas paridades, aproximadamente $-1{,}41692688306765\cdot10^{-16}$ e $-1{,}41423054312031\cdot10^{-16}$. Esta identificação aplica-se ao monômio global $t^{-4}$, com as primitivas acima. Uma restrição a faixas de frequência exige calcular o operador restrito e controlar o resto da expansão.

Suponha que a forma da cauda tenha operador autoadjunto $T\succeq\delta I$ com $\delta>0$, e acoplamento limitado $C$ da cabeça para a cauda. Para $e=e_{n_0}$ e $1+\alpha\langle e,T^{-1}e\rangle>0$, a atualização $T_\alpha=T+\alpha ee^*$ permanece coerciva. O inverso de Sherman–Morrison é verificável por multiplicação em $\mathcal D(T)$. Para a mesma cabeça e o mesmo acoplamento resulta

\[
 S(T_\alpha)-S(T)
 =\frac{\alpha}{1+\alpha\langle e,T^{-1}e\rangle}
   (C^*T^{-1}e)(C^*T^{-1}e)^*.
\]

Para $\alpha<0$ basta $|\alpha|<\delta$ para certificar o sinal do denominador. Uma proposta $\psi\in\mathcal D(T)$ permite verificar a resposta pela cota $\|T^{-1}e-\psi\|\le\delta^{-1}\|e-T\psi\|$. O erro da resposta projetada fica limitado pelo produto dessa cota com $\|C\|$. A aplicação à cauda física requer a mesma forma, $C$, e um recinto para essa resposta. O certificado aqui estabelece o defeito analítico e a fórmula de atualização sob hipóteses explícitas.
