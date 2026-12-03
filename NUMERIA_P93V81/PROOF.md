# Orçamentos da condição de Schur para a janela de 19

Seja $a$ a meia-largura racional autenticada, com $\log(19)<2a<\log(23)$. Use $d\omega=dt/(2\pi)$ na transformada $\widehat f(t)=\int f(x)e^{itx}\,dx$. O símbolo regular contém as onze potências de primos até 17. A translação de 19 entra no débito de borda. Em cada paridade, $\phi_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$ e $\widehat\phi_n(t)=i^n\sqrt{2a(2n+1)}j_n(at)$. Integrar sobre frequências positivas usa $dt/\pi$. Para graus $n,m$ de mesma paridade, a fase do produto é $(-1)^{(n-m)/2}$.

## Cota GL120 de cada painel

A continuação holomorfa do símbolo deslocado é

$$
s(z)=\tfrac12\bigl(\psi(1/4+iz/2)+\psi(1/4-iz/2)\bigr)-\log\pi-2
-\sum_{q=p^k\le17}\frac{2\log p}{\sqrt q}\cos(z\log q).
$$

No eixo real, a soma das digamas recupera a parte real. Nos 64 painéis de comprimento $1/4$, até 16, a elipse $E_4$ tem altura $15/64$. A parte real de cada argumento da digama é pelo menos $17/128$. Nos 281 restantes, use $\psi(w)=\psi(w+8)-\sum_{j=0}^7(w+j)^{-1}$. A altura é no máximo 15, $\Re(w+8)\ge3/4$ e os denominadores da recorrência têm módulo ao menos $7/2$. Os argumentos ficam afastados dos polos nas elipses fechadas.

Para $\Re w>0$, Binet dá $|\psi(w)-\log w+1/(2w)|\le 1/(12(\Re w)^2)$. Use $|w^2+u^2|\ge(\Re w)^2$ e a integral térmica $1/24$. Arb encerra o logaritmo pelo módulo e pelo argumento, a recorrência pelas distâncias aos polos e cada cosseno por $\cosh(|\Im z|\log q)$. O produto holomorfo $\widehat\phi_n(z)\widehat\phi_m(-z)/\pi$ tem módulo no máximo $2a e^{2a|\Im z|}/\pi$. Esses valores verificam as novas envoltórias $100$ e $10^{39}$.

Com envoltória $M_J$, a cauda de Chebyshev após grau 239 tem norma supremo no máximo $8M_J/(3\cdot4^{240})$. A integral e GL120 coincidem sobre o polinômio e ambas têm massa positiva $|J|$. O erro por entrada fica abaixo de $16 |J|M_J/(3\cdot4^{240})$. Somar os 345 limites dá $E$. Para um bloco de ordem $n$, o limite em norma é $nE$. As operações nos nós, nos pesos e nas funções de Bessel recebem recintos Arb separados. A localização e os débitos constantes por banda usam o primitivo de Wronskian. [Tabela por painel](quadrature-panels.json)

## Localização e núcleos assinados

A tabela V.80 valida $s(t)\ge-d(t)$ a partir de $T$, e Binet garante $s>0$ acima de $6\cdot10^6$. Young separa a Gram de cada bloco de déficit entre os primeiros 600 modos e seu ortogonal, com coeficientes $k$ e $k/(k-1)$. O agrupamento de células e componentes preserva a soma das Grams positivas.

Em frequência positiva, na paridade de sinal $\sigma\in\{+1,-1\}$, o núcleo é

$$
K_\sigma(t,u)=\frac{\sin(a(t-u))}{\pi(t-u)}+
\sigma\frac{\sin(a(t+u))}{\pi(t+u)}.
$$

O segundo primitivo $F(x)=(x\operatorname{Si}(ax)+\cos(ax)/a)/\pi$ permite avaliar a média do núcleo sobre um par de células por diferenças centradas. A separação ortogonal da avaliação Fourier em médias e resíduos dá a soma exata das duas formas. Para comprimento de célula $h=1/16$, Poincaré dá a constante $h^2/\pi^2$ para o resíduo quadrático. Plancherel limita a norma quadrática da derivada de $\widehat f$ por $a^2$ vezes a norma quadrática de $f$. Assim, com massa máxima $m_{\max}$ por célula, o custo residual de um bloco é $m_{\max}ha^2/\pi^2$. O bloco das médias preserva o sinal em cada paridade e recebe uma cota por LDL intervalar.

Fora da diagonal de blocos, uma redução inteira de fase com intervalos de $a$ e $\pi$ controla o seno. Os quadrados ponderados fornecem cotas Hilbert–Schmidt. A comparação de Schur usa pesos positivos por paridade. As aproximações em ponto flutuante só propõem pesos e cotas locais. O verificador revalida as cotas arquivadas por LDL dirigido e somas racionais. Para a cabeça de 600 modos, a comparação com a V.80 uniforme usa a ordem ponto a ponto entre os multiplicadores $k$ e 32. Para a reserva da cauda, adota-se $71/40$.

## Complemento infinito, acoplamento e ponte quantitativa

O termo de 19 tem peso $\kappa=\log(19)/\sqrt{19}$ e atua em duas faixas de comprimento $\delta=2a-\log(19)$. Young com parâmetro $\eta=8/15$ separa em $\Omega$ as frequências baixas e altas. A reserva de Binet da V.79 absorve a parte alta. Por Parseval e Cauchy–Schwarz, a norma supremo ao quadrado da derivada da parte baixa é limitada por $\Omega^3/(3\pi)$ vezes a norma quadrática de $f$. Integrar a perda nas duas faixas, usando a paridade, dá o débito $\varepsilon I+\gamma ee^*$, com

$$
e(x)=\frac{\sin(\Omega(a-x))}{\pi(a-x)},\qquad
\gamma=4\kappa(1+\eta)\delta,\qquad
\varepsilon=\frac{\gamma\delta^2\Omega^3}{9\pi}.
$$

Usamos coeficientes superiores dirigidos e a cota $\|e\|^2<16\,000\,000$. O minorante é $M=2I+K_T+\Pi-B-c(I-P_{600})-\varepsilon I-\gamma ee^*$, onde $K_T$ usa o símbolo regular de baixa frequência. O polo é $\Pi=2(-1)^p vv^*$ na paridade $p$, com $v=P_p e^{x/2}$. Tome $P=P_{3450}$, $Q=I-P$ e $D=QMQ$. O débito localizado satisfaz $QBQ=0$.

Em cada banda $[l,r]$, aproxime $e^{iatx}$ em $x\in[-1,1]$ por Chebyshev até grau $2N-1$. Para $N=3450$, $\rho>1$, $d=\rho-\rho^{-1}$ e $a_-<a<a_+$, a massa da cauda é limitada por

$$
g_{[l,r]}\le
\frac{8a_+ e^{a_+rd}\rho^{-4N}}{\pi(1-\rho^{-1})^2}
\min\{r-l,1/(a_-d)\}.
$$

Integre a envoltória exponencial do resíduo quadrático com $dt/\pi$. A cota em toda a faixa baixa é menor que $8{,}791\times10^{-44}$. O déficit baixo usa $|s|<20$. O resto de Taylor do polo dá $\|Qv\|^2<15/(6900!)^2$. Subtraia de $2-c$ as perdas de frequência baixa, polo, borda e erro escalar. Isso dá o piso racional $\mu>0$ de $D$.

Para $C=PMQ$, os sete blocos espectrais, o polo e a borda têm nove pesos positivos $w_i$ que somam 1. Cauchy–Schwarz dá $CC^*\preceq\sum_i C_iC_i^*/w_i$. Na banda $J_i$, $C_iC_i^*\preceq400g_iG_i$. O polo cruza com norma menor que $48/6900!$. Para a borda, o produto cruzado é limitado por $\gamma^2\|e\|^2(Pe)(Pe)^*$. Dividir pelo piso $\mu$ e aplicar os pesos produz $R\succeq CC^*/\mu$ e a cabeça suficiente $H=A-R$. A disjunção das frequências limita a norma da parcela espectral pelo maior dos sete multiplicadores. Some a isso os débitos de polo e borda.

A eliminação satisfaz $\|D^{-1}C^*\|\le\sqrt{\|R\|/\mu}\le\tau$. Se a cabeça completa satisfizer $H\succeq\alpha I$ em uma paridade, completar o quadrado com $q+D^{-1}C^*p$ dá

$$
M\succeq\frac{\min(\alpha,\mu)}{(1+\tau)^2}I.
$$

Na comparação com o esquema V.80 uniforme, a redução dos fatores de Young diminui o débito localizado em ordem de Loewner. A redução de $c$ diminui o débito escalar no complemento dos 600 modos e eleva $mu$. Os multiplicadores de Schur são produtos de Gram positivos com coeficientes proporcionais a $1/mu$. Portanto, a nova cabeça suficiente domina a cabeça obtida com o orçamento V.80 uniforme, usando o mesmo símbolo, largura, corte e pesos de acoplamento.

A conclusão para a janela exige o teste no corte completo nas duas paridades. Os pilotos de 200 e 400 usam somente as respectivas compressões. Um eventual Rayleigh negativo nessas matrizes tem alcance no minorante calculado. [Orçamento racional por bandas](analytic.json)
