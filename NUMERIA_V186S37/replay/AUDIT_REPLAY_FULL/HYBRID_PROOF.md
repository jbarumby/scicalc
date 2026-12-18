# Combinação espacial e espectral em \(N=1050\)

Considere a largura racional \(a\) autenticada em V85 e na preparação V97.
Paridade \(p=0\) denota par e \(p=1\) denota ímpar. \(P_N\) projeta
sobre os primeiros \(N=1050\) polinômios de Legendre normalizados da
paridade, e \(Q_N=I-P_N\). As formas abaixo são as da identidade física
de S32, no domínio da forma logarítmica, com extensão por zero no eixo real.

## Núcleo espectral exato

Use as funções \(k_{t,0}(x)=\cos(tx)/\sqrt{\pi}\) e
\(k_{t,1}(x)=\sin(tx)/\sqrt{\pi}\) em \([-a,a]\) e \(t\ge0\).
A síntese usa \(K_p f(t)=\langle k_{t,p},f\rangle\) e medida \(dt\).
Plancherel dá \(\|K_p f\|_{L^2(dt)}=\|f\|_2\).
A paridade cruzada se anula identicamente por simetria do intervalo.
As identidades de produto de cossenos e senos dão o núcleo exato
\[
G_p(t,s)=\frac a\pi\left[
\mathrm{sinc}(a(t-s))+(-1)^p\mathrm{sinc}(a(t+s))\right],
\quad\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1.
\]
Por exemplo, \(G_0(0,0)=2a/\pi\) e \(G_1(0,0)=0\).
A projeção na cauda substitui esse núcleo por
\[
G_{p,Q_N}(t,s)=G_p(t,s)
-\sum_{j=0}^{N-1}g_{2j+p}(t)g_{2j+p}(s),
\qquad
g_n(t)=(-1)^{\lfloor n/2\rfloor}
\sqrt{2a(2n+1)/\pi}\,j_n(at).
\]
A fase vem da integral de Fourier de \(P_n\) e da remoção de \(i\) no
setor ímpar. Para \(v\ge0\) limitado e de suporte compacto, segue
\[
\operatorname{tr}\!\left[Q_NK_p^*vK_pQ_N\right]
=\int_0^\infty v(t)\rho_p(t)\,dt,\qquad
\rho_p(t)=G_{p,Q_N}(t,t)=\sum_{j=N}^\infty |g_{2j+p}(t)|^2 .
\]
A passagem pela série usa Tonelli, pois os termos da diagonal são
não negativos. No código, calcula-se uma cota pela última expressão
com o envelope de Bessel de V85/S31, evitando a subtração numérica de
dois núcleos quase iguais. O teste independente integra produtos
dos Taylor racionais de seno ou cosseno e limita o resto em Arb.
A contribuição por célula, portanto, tem a massa espectral dada por
\(dt\). Nenhum fator de quadratura discreta entra no certificado.

## Cota espacial com o termo 23 incluído

A parte aritmética física é a forma de
\[
A=\sum_{q\in\mathcal Q}\kappa_q(T_{\log q}+T_{-\log q}),
\qquad \kappa_{r^k}=\frac{\log r}{\sqrt{r^k}},
\]
onde \(T_u\) é a translação comprimida à janela e
\(\mathcal Q=\{2,3,4,5,7,8,9,11,13,16,17,19,23\}\).
A condição \(\log23<2a<\log25\) elimina os termos seguintes.
A mesma parcela também tem representação espectral
\(\int_0^\infty \sum_q2\kappa_q\cos(t\log q)|K_p f(t)|^2dt\).
Essa identidade por Plancherel permite escolher a representação
espacial sem somar o débito das translações ao símbolo que já as contém.

Divida o intervalo em \(J=4096\) células com pesos inteiros positivos
\(w_i\) e extensão nula dos pesos fora da janela. Para cada deslocamento
escreva \(uJ/(2a)=d+\xi\), \(0<\xi<1\). Em uma célula \(i\), o
destino é \(i+d\) ou \(i+d+1\), conforme a coordenada local fica
abaixo ou acima de \(1-\xi\). Os 26 limiares são comuns a todas as
células e sua ordem estrita é certificada por Arb. Arredonde cada
coeficiente para cima na malha \(2^{-48}\) e limite
\[
c=\max_{i,\theta\in[0,1)}
 \frac{\sum_{q,\pm}\lceil 2^{48}\kappa_q\rceil
                 w_{i+d+1_{\theta\ge1-\xi}}}{2^{48}w_i}.
\]
O máximo é verificado por somas inteiras nos intervalos de cada linha.
Young com a razão de pesos, seguido da simetria \(T_u^*=T_{-u}\),
dá \(|\langle f,Af\rangle|\le c\|f\|^2\).
O termo 23 já integra esta cota. O débito de borda por Young em
frequência da S32 e o cap de déficit \(49/25\) pertencem a outras
estimativas da parcela aritmética. Nenhum deles entra nesta combinação.

## Débito arquimediano ponderado em frequência

Escreva
\(\alpha(t)=\Re\psi(1/4+it/2)-\log\pi\). A cota de Binet de S32
é \(L(t)=\log(t/(2\pi))-2/t^2-1/(3t)\) para \(t>0\).
Ela é crescente, com derivada
\(L'(t)=1/t+4/t^3+1/(3t^2)\) decrescente. A série para a digama
dá também \(\alpha(t)\ge\alpha(0)\).

Fixe \(s=1300\), \(r=1338\) e \(\ell\le L(r)\) dirigido.
Por monotonicidade, \((\ell-\alpha(t))_+=0\) em \([r,\infty)\).
Para \(t\le s\), a perda é limitada por \(\ell-\underline{\alpha(0)}\).
Para \(s\le t\le r\), vale a cota
\[
(\ell-\alpha(t))_+\le L(r)-L(t)\le L'(s)(r-t).
\]
O envelope evanescente V85/S31 fornece \(M,\lambda>0\) tais que
\(\rho_p(t)\le M\lambda e^{-\lambda(r-t)}\) em \([0,r]\).
De fato, com \(n_0=2N+p\), \(X\ge ar\) e \(X<n_0\), a recorrência de
razões de \(j_n\) dá uma majorante \(q<1\) para \(j_{n+1}(x)/j_n(x)\)
em \(x\le X\) e \(n\ge n_0\). A derivada logarítmica de \(j_{n_0}\)
é minorada por \(\sigma=n_0/X-q>0\). As parcelas de paridade
se somam pela série \(\sum_{m\ge0}(2n_0+4m+1)q^{4m}\), e
\(\lambda=2a\sigma\). O valor-âncora \(j_{n_0}(X)\) é obtido
pela função cilíndrica em Arb.

Integre as duas majorantes anteriores com o envelope. Com \(d=r-s\),
o débito positivo é no máximo
\[
D_p=M(\ell-\underline{\alpha(0)})e^{-\lambda d}(1-e^{-\lambda s})
+\frac{ML'(s)}{\lambda}\left[1-(1+\lambda d)e^{-\lambda d}\right].
\]
Tomar o traço de \(Q_NK_p^*(\ell-\alpha)_+K_pQ_N\) cobre
sua norma de operador. O polo par é positivo. No setor ímpar, o
débito \(d_{\rm pole}\) é no máximo \(2\|Q_N e^{x/2}\|^2\), com
o resto do Taylor de grau \(2N-1\) certificado pela rotina de S31.
Assim a compressão de Weil satisfaz
\[
W_p(f)\ge(\ell-c-D_p-d_{\rm pole})\|f\|^2
\quad (f\in Q_N H_p\cap\mathscr D_p).
\]
A 384 e 512 bits, os pisos diádicos dão os decimais inferiores
\(0{,}65752\) no par e \(0{,}65799\) no ímpar. O corte \(N\) permanece 1050.

## Alcance na cadeia histórica

A combinação é verificável apenas com a normalização física de S32 e o
núcleo exato acima. Para transportar o resultado a S36, é preciso
autenticar seus arquivos e conferir a igualdade da largura, da medida
espectral, da separação por paridade, dos projetores e do operador
subjacente. Em particular, um núcleo discretizado tem os pesos positivos
do quadrador na forma, ou suas raízes nas linhas da matriz de síntese.
A prova contínua não depende de tal discretização e não autentica
a matriz S36. A comparação com S36 continua limitada à igualdade
matemática prevista quando essas normalizações coincidirem.

O piso dá um inverso limitado para a compressão física \(D\) na
cauda e não basta para concluir a positividade da forma integral.
Com a cabeça \(H\) e o cruzado \(C=Q_NWP_N\), a condição ainda é
uma verificação rigorosa de \(H-C^*D^{-1}C\). Um possível uso do
núcleo de S36 é calcular um testemunho físico \(X\) com
\(Z=C-DX\) controlado na métrica da cauda. Então
\[
C^*D^{-1}C=X^*C+C^*X-X^*DX+Z^*D^{-1}Z
\preceq X^*C+C^*X-X^*DX+\frac{Z^*Z}{d},
\qquad D\succeq dI .
\]
Esse controle pede ainda as colunas cruzadas corretas na mesma
forma e domínio. Para uma matriz histórica de minorante, pede
também a vinculação de cada débito a essa forma. Os indicadores L2,
L3 e RH continuam falsos.

## Reprodução

Execute na raiz do pacote com o ambiente Python/Arb usado no replay S32.
Os parâmetros dados reproduzem os recintos principais. A opção
`--bits 512` produz o controle em segunda precisão.

```sh
export PYTHONPATH=".${PYTHONPATH:+:$PYTHONPATH}"
python AUDIT_REPLAY_FULL/hybrid_tail.py \
  --prepared NUMERIA_V186S32/sources/v97-prepared.zip \
  --out /tmp/S32-HYBRID.json
cmp /tmp/S32-HYBRID.json AUDIT_REPLAY_FULL/results/HYBRID.json
python AUDIT_REPLAY_FULL/test_hybrid_tail.py -v
python -O AUDIT_REPLAY_FULL/test_hybrid_tail.py -v
```
