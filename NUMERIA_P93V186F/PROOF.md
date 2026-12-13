# V186-F — Teorema de certificação finita

Fixe uma paridade. A síntese física da cabeça é $[A_0,V]$, onde $A_0=[P_{600},U_{600}]$ tem colunas ortonormais e $V=(I-A_0A_0^*)F$ contém as 50 novas direções. A geometria admitida deve provar $G=V^*V=I-JJ^*\succ0$ com o mesmo $J$ usado na quadratura. Para qualquer precondicionador diádico não singular $R$, a métrica é $\mathcal M=\operatorname{diag}(R^*R,G)$ nas coordenadas $\operatorname{diag}(R,I)$. A prova não requer um fator particular. Reusar $C$ histórico requer a identidade do fator que produziu aquele bloco.

**Hipóteses.** A cabeça $H_0$ deve ser a cabeça V97 da mesma forma suficiente de Weil, com os débitos analíticos históricos embutidos. O operador analítico original deve admitir a decomposição e a complementação de Young da mesma janela, das mesmas bandas e dos mesmos momentos. A preparação V97 deve vincular $Q_{600}$, $U$, as abscissas e pesos GL144 e os coeficientes beta aos recintos de $B,D$. O ledger de painéis deve cobrir exatamente a partição prescrita. Os débitos remanescentes devem ser cotas de norma nas coordenadas usadas ou majorantes matriciais em ordem de Loewner.

Escreva $\mathcal P$ para os 248 painéis montados, $\mathcal O=\{103,104,105,106,107,108\}$ e $\mathcal A$ para os 95 painéis da omissão analítica. Se $C=R^*\sum_{p\in\mathcal P}B_p$, ponha

$$
\widehat C=C+R^*\sum_{p\in\mathcal O}B_p,\qquad
\widehat D=(2-c_p-\ell_p)G+\sum_{p\in\mathcal P\cup\mathcal O}D_p.
$$

A perda física $\ell_p$ aparece no bloco novo como $\ell_p G$. Ela permanece embutida em $H_0$ uma única vez. Para o polo, a aproximação tem suporte em $P_{600}$. Seu resto já está em $\ell_p$. Para a borda, os blocos misto e novo são cobrados separadamente, pois a contribuição ao bloco superior já está na cabeça. Os painéis de $\mathcal O$ entram com o sinal completo de $s(t)-\beta_j$ e preservam o erro analítico da regra GL144. Os dois blocos são adicionados por soma intervalar dirigida. A correção escalar relativa a $\mathcal O$ desaparece da matriz com inclusão direta.

Se $e$ majora somente os débitos restantes nas coordenadas transformadas, o menorante suficiente é

$$
K=\begin{pmatrix}R^*H_0R&\widehat C\\\widehat C^*&\widehat D\end{pmatrix}-eI.
$$

Para $h\ge0$, defina $L=R^*H_0R-hR^*R-eI$ e $Q=\widehat D-hG-eI$. Se $L\succeq bI$ com $b>0$ e, para uma proposta exata $X$, a matriz

$$
Q-X^*\widehat C-\widehat C^*X+X^*LX-b^{-1}(\widehat C-LX)^*(\widehat C-LX)
$$

for definida positiva em toda a caixa intervalar, então $K\succ h\mathcal M$. Com $Z=\widehat C-LX$, a identidade de completar quadrados fornece $\widehat C^*L^{-1}\widehat C=X^*\widehat C+\widehat C^*X-X^*LX+Z^*L^{-1}Z$. A última parcela é no máximo $Z^*Z/b$. Assim o teste prova o complemento de Schur sem depender de uma inversão intervalar de $L$. A positividade da matriz física de 662 dimensões segue da injetividade de $\operatorname{diag}(R,I)$ e da positividade de $G$. Uma falha num pivô ou num recinto deixa o teste inconclusivo.

As hipóteses devem vincular a mesma forma entre as etapas. A sobreposição de recintos é um teste de compatibilidade. A identidade funcional vem da decomposição de Fourier–Legendre, do núcleo projetado e dos pesos assinados. [Identidade do operador](OPERATOR_IDENTITY.md) · [Inclusão direta](DIRECT_OMISSION_INCLUSION.md) · [Omissões analíticas](ANALYTIC_CLOSURE.md) · [Verificação matricial](SCHUR_CERTIFICATION.md)
