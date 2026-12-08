# NUMERIA P93-V112 — gate de atualização de baixo posto Woodbury/Schur

## Resultado desta etapa

Foi criado um precondicionador reutilizável, exato e dyádico `R` para cada cabeça V97 600+12. Cada `R` é triangular superior e tem dimensão 612. A proposta de ponto foi gerada uma vez e, após serialização compacta, sua congruência foi refeita em Arb a 768 bits nas duas paridades. A matriz arquivada de entrada já inclui o débito GL ordinário único da V97/V108; não houve nova quadratura nem novo débito GL.

O precondicionador não é uma fatoração simbólica exata `H=LL*`. É uma transformação triangular racional/dyádica proposta numericamente e verificada por aritmética intervalar dirigida:

\[
T_0=R^* A_0 R,
\qquad A_0=H_{600}-\tau I.
\]

Para o caso `tau=0` da cabeça certificada, o teste de dominância diagonal de `T_0` provou `T_0 \succeq \gamma I` com os seguintes limites inferiores dyádicos:

| Paridade | Dimensão | limite inferior `gamma` para `R* H R` |
|---|---:|---|
| 0 | 612 | `1552518092300708935148979488462502555256886017116696611139052037856526938918207319521555461739469616965329856218337181547890745022200693894025133299495052468156221663328021438974765064534650722739559825844822495235604854716659888355 × 2^-768` |
| 1 | 612 | `1552518092300708935148979488462502555256886017116696611139052038026050099110269414831378211646796419790641867402242964105397560221563061652312432384380353134710128977856281961858482040390867836197634365746747737054957638798450159443 × 2^-768` |

Os intervalos dirigidos de todos os elementos de `R*H R` foram usados na verificação; os pisos acima são o mínimo certificado entre os limites diagonais menos somas das magnitudes dos termos fora da diagonal. `R` e os pisos estão ligados por hash à cabeça final V97. O artefato compacto tem SHA-256 `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed` e é entregue separadamente como `v108-reusable-congruence.json.gz`.

O fator/piso arquivado certifica especificamente `tau=0`, isto é, a cabeça V108 já certificada. Para qualquer `tau>0`, é obrigatório provar separadamente `R* (H- tau I) R = T_0 - tau R*R \succeq gamma_tau I` em Arb (ou provar `lambda_min(H)>tau` com um piso absoluto vinculado). Não se pode reutilizar `gamma` sem debitar o termo `tau R*R`.

## Representação da correção V111/V112

Na notação racional do anexo, para direções de posto `r`, seja `B=Z* G Z`, `X=Z* K` e

\[
L=\eta^{-1}(X^*M+M^*X-M^*BM).
\]

O majorante `L` pode ser indefinido: ele é um lower bound da correção exata, não necessariamente PSD. Ele tem representação de posto no máximo `2r`:

\[
U=[X^*,\ M^*],\qquad
C=\eta^{-1}\begin{bmatrix}0&I_r\\ I_r&-B\end{bmatrix},
\qquad L=U C U^*.
\]

Como `eta>0`, `C` é não singular e

\[
C^{-1}=\eta\begin{bmatrix}B&I_r\\I_r&0\end{bmatrix},
\]

portanto essa inversão não exige um solve intervalar de `B`. A matriz antiga corrigida e deslocada é `A_1=A_0+U C U*`. Pela congruência previamente verificada,

\[
R^*A_1R=T_0+V C V^*,\qquad V=R^*U.
\]

Considere o bloco simétrico

\[
\mathcal M=\begin{bmatrix}T_0&V\\V^*&-C^{-1}\end{bmatrix}.
\]

Aplicando complemento de Schur pelos dois blocos diagonais,

\[
\operatorname{In}(T_0)+\operatorname{In}(-C^{-1}-V^*T_0^{-1}V)
=\operatorname{In}(-C^{-1})+\operatorname{In}(T_0+VCV^*).
\]

Como `T0` é certificadamente positiva e `-C^-1` tem inércia `(r,r,0)`, a positividade estrita da cabeça corrigida equivale a certificar que a matriz **apenas `2r × 2r`**

\[
S=-C^{-1}-V^*T_0^{-1}V
\]

tenha exatamente `r` pivôs positivos e `r` negativos, sem pivô nulo. O gate `certify_inertia` existente em `NUMERIA_P93V40.interval_ldl` usa LDL com sinais de pivô predeterminados e recintos Arb; uma fatoração de dimensão 612 não é refeita para cada proposta `M`.

A fórmula de Woodbury reutilizável é

\[
(T_0+VCV^*)^{-1}=T_0^{-1}-T_0^{-1}V(C^{-1}+V^*T_0^{-1}V)^{-1}V^*T_0^{-1}.
\]

Depois do teste de inércia, o solve de dimensão `2r` também permite atualizar o inverso aplicado a novos acoplamentos.

## Controle rigoroso dos solves sem inverter intervalos

Não se deve substituir `T0^-1` por uma inversa de midpoints. Para cada matriz de colunas `V`, escolhe-se uma proposta dyádica fixa `Q` (por exemplo, o midpoint arredondado para dyádicos) e calcula-se com Arb o residual intervalar

\[
E=V-T_0Q.
\]

Do limite certificado `T0 \succeq \gamma I`, segue `||T0^-1||_2 \le 1/\gamma`. Assim,

\[
V^*T_0^{-1}V=\operatorname{sym}(V^*Q)
+\operatorname{sym}(V^*T_0^{-1}E).
\]

Uma cota entrywise explícita para o segundo termo é

\[
|\operatorname{sym}(V^*T_0^{-1}E)_{ij}|
\le \frac{\|v_i\|_2\|e_j\|_2+\|v_j\|_2\|e_i\|_2}{2\gamma}.
\]

As normas são majoradas por recintos Arb das somas de quadrados; os restos da multiplicação `T0 Q`, dos dados `G,K,Z,M` e da transformação por `R` também devem permanecer em Arb. Os extremos dyádicos são arredondados para fora. O gate pequeno aceita somente a matriz intervalar inteira e deve rejeitar qualquer pivô cuja faixa contenha zero. Se a proposta não produzir inércia estrita, o resultado é inconclusivo; aumentar precisão acima de 768 bits ou usar midpoint como prova não é permitido.

Associando produtos, `T0 Q=R* A0 (R Q)` pode ser calculado como três produtos matriz-vetor/bloco; com `r` colunas, o custo é `O(612^2 r)`. Esse trabalho é quadrático em 612 por coluna e não repete uma fatoração `O(612^3)`. Para vários candidatos da mesma cabeça, `R`, `gamma` e a referência V97 permanecem fixos.

## Extensão para os 200 modos novos

Depois de certificar `A1>0`, escreva a cabeça aumentada por blocos como

\[
\begin{bmatrix} A_1&E\\E^*&D\end{bmatrix}.
\]

O gate final é o complemento de Schur `D-E*A1^-1 E`. Não se constrói uma nova fatoração 812×812. Primeiro calculam-se, com os solves residuais acima, os produtos de base `A0^-1 E`, `A0^-1 U`, `U*A0^-1U` e `U*A0^-1E`; então Woodbury dá

\[
D-E^*A_1^{-1}E
=D-E^*A_0^{-1}E+P^*W^{-1}P,
\quad W=C^{-1}+U^*A_0^{-1}U,
\quad P=U^*A_0^{-1}E.
\]

O Schur de tamanho 200 é então certificado por congruência/LDL intervalar e deve passar nas duas paridades. A métrica e o orçamento exterior fixo continuam sendo os da formulação V93B/V108; qualquer alteração nesses termos precisa entrar no mesmo Schur.

## Limite do certificado atual

Esta etapa **certificou a transformação baseline V108**, mas **não certificou uma correção direcional V112 real**, nem 800+12. O pacote recebido contém somente álgebra racional/SymPy, seis testes sintéticos e logs; afirma expressamente não conter Arb nem ganhos medidos no operador real. Não há nele recintos certificados para `G,K,Z,M`, identificação do `D` excepcional V93B com o operador da desigualdade, nem dados dos blocos de acoplamento aos novos 200 modos. Portanto ainda não há matriz `S` real `2r×2r` para submeter ao gate nem Schur de 200×200 para testar.

A próxima entrada necessária é o artefato V111/V112 real com hashes, fonte, `G` e piso positivo, `K`, propostas `Z,M` dyádicas fixas, intervalos Arb dos produtos e orçamento explícito dos demais débitos. Até então, o ganho é um critério/protocolo certificado e uma base antiga reutilizável — não uma certificação de correção ou de 800 modos.
