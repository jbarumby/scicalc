# A geometria histórica e a ponte para a forma de Weil

## Vínculos verificados

A auditoria verificou os SHA-256 externos e as 279 entradas dos manifestos internos dos pacotes S27C, S32, S37, S38, S41 e S42. Também verificou o artefato J3600 e seu membro JSON. O ZIP preparado da V97 é idêntico byte a byte dentro da S32 e da S37. Os hashes de `nodes.json` e `refined-gram.json` coincidem com os registrados em J3600. O recibo S42 reproduziu a contenção dos primeiros 400 modos do artefato J3600 nos 4.800 recintos da mesma paridade em J400. A S43 revalidou o recibo e reproduziu exatamente o seu piso de Gershgorin usando os recintos J3600, antes de calcular as novas cotas métricas. [Certificado](HISTORICAL_BRIDGE.json)

| Etapa | Resultado aplicável e condição de transferência |
| --- | --- |
| V85 | Fixa a largura histórica, o símbolo regular com doze potências primas até 19 e o tratamento separado da potência prima 23 por uma perda de borda. As quadraturas se aplicam às parcelas e intervalos especificados no orçamento. |
| V87 | A localização fornece o cap $49/25$ para o complemento do projetor enriquecido. A auditoria S32 obteve testemunhos dirigidos contra a sua transferência para o complemento puramente Legendre com a reserva histórica $1/16$. |
| V97 | O preparo autenticado define os nós e o Gram refinado da família de 12 funções. A compressão de 612 dimensões tem contribuições ordinárias, excepcionais, de quadratura, de polo e de borda que ainda precisam de cotejo com a correspondente cabeça histórica no operador usado pela S30. |
| S27C | Os blocos discretos brutos e o Gram portátil têm proveniência verificável. A identidade byte a byte com os blocos dados à S30 autentica a entrada discreta. A reconstrução com o operador comum exige vincular as amostras aos integrandos, as quadraturas ao domínio e os termos analíticos à montagem. |
| S28 | Birman–Schwinger exige um mesmo operador positivo $B$, os canais negativos $U$ e controle de qualquer resíduo $E$ na decomposição $W=B-U^*U+E$. O operador $B_{\rm hist}$ e os canais originais permanecem sem ligação demonstrada com a forma física. |
| S30 | O replay verifica condicionalmente $K400$, que já incorpora o débito de Schur e a relaxação da inversa da cabeça. A positividade condicional diz respeito à construção histórica no seu próprio espaço e orçamento. |
| S37 | As translações físicas incluem as treze potências até 23 com a medida logarítmica, paridade e pesos físicos. A forma tem digama crescente, translações limitadas e polo de posto um por paridade. A comparação útil com a montagem limitada é uma desigualdade de formas no domínio comum. |
| S41–S42 | Os pilotos físicos empregam a mesma forma e o corte Legendre $N=1050$. A autenticação J3600–J400 vincula a geometria histórica no prefixo. Um certificado de piloto e um recinto geométrico deixam pendente a identidade analítica de operador da S30. |

## Cotas métricas dirigidas

Fixe a paridade e denote por $E_n$ tanto a síntese dos primeiros $n$ polinômios ortonormais quanto o espaço gerado, conforme o contexto. Seja $U=U_{600}$ a síntese ortonormal da base enriquecida, ortogonal a $E_{600}$. Para $F_N$ formado pelos modos de 601 a $N$, defina

$$
J_N=F_N^*U,\qquad V_N=F_N-UJ_N^*,\qquad G_N=V_N^*V_N=I-J_NJ_N^*.
$$

Consideramos $N=1000,1050,3600$. O menor autovalor de $G_N$ é $1-\|J_N\|^2$, que também é o menor autovalor da matriz de ordem 12 $I-J_N^*J_N$. O verificador arredonda os extremos dos recintos J3600 para fora na malha $2^{-768}$. Produtos e somas dos recintos para $J_N^*J_N$ usam inteiros na escala $2^{-1536}$. Os recintos simétricos de $I-J_N^*J_N$ são arredondados para fora na malha $2^{-128}$. Se $A$ é a matriz dos centros arredondados e $r$ a maior soma das distâncias máximas aos extremos numa linha, a diferença tem norma espectral no máximo $r$. Verificamos $A-\sigma I\succ0$ por menores principais inteiros, usando o algoritmo de Bareiss com divisões exatas verificadas. A avaliação com deslocamento certificado fornece $\lambda_{\min}(G_N)>\sigma-r$. O primeiro deslocamento superior da busca tem pelo menos um menor principal não positivo, de onde $\lambda_{\min}(G_N)\le\sigma_++r$. Os limites completos são diádicos no JSON. As cotas inferiores arredondadas abaixo são para leitura.

| Corte Legendre | Par | Ímpar |
| --- | ---: | ---: |
| 1000 | 0,82450052 | 0,82294648 |
| 1050 | 0,79904008 | 0,79744865 |
| 3600 | 0,00187148 | 0,00187196 |

Escreva $J_{1050}=\binom{J_{1000}}{J_+}$ e $A_{12}=I-J_{1000}^*J_{1000}$. A identidade $G_{1000}J_{1000}=J_{1000}A_{12}$ implica que o complemento de Schur de $G_{1000}$ em $G_{1050}$ é

$$
I_{50}-J_+\bigl(I+J_{1000}^*G_{1000}^{-1}J_{1000}\bigr)J_+^*
=I_{50}-J_+ A_{12}^{-1}J_+^*.
$$

Se $b$ é o majorante exato de norma para $J_+^*J_+$ por somas de linhas e $g_{1000}$ é o piso certificado de $A_{12}$, esse Schur é minorado por $(1-b/g_{1000})I_{50}$. Os novos limites são maiores que $0{,}96022096$ no par e $0{,}96092237$ no ímpar. Assim a geometria de enriquecimento passa pelo corte 1050 com ampla reserva métrica. O piso muito menor em 3600 quantifica uma diferença de condicionamento que precisa ser preservada nos débitos que mudam de coordenadas.

## Condição suficiente para transportar a minoração

Sejam $A_0=[E_{600},U]$ e $S=[A_0R,V_{1000}]$, com (R) o fator histórico autêntico inversível. Ponha $P=\binom{I_{600}}{0}$ e $Z=\binom{0}{J_{1000}^*}$. A inclusão da compressão puramente polinomial é

$$
L=\begin{pmatrix}R^{-1}P&R^{-1}Z\\0&I_{400}\end{pmatrix},
\quad SL=[E_{600},F_{1000}],
\quad S^*S=\operatorname{diag}(R^*R,G_{1000}).
$$

Para uma mesma forma histórica (T) definida em todo esse espaço, ponha $A=A_0^*TA_0$, $B=A_0^*TV_{1000}$ e $D=V_{1000}^*TV_{1000}$. A matriz na base histórica é $M=\begin{pmatrix}R^*AR & R^*B\\ B^*R & D\end{pmatrix}$. Seu pullback em $E_{1000}$ contém os blocos $P^*AP$, $P^*(AZ+B)$ e $Z^*AZ+Z^*B+B^*Z+D$. A expressão evita formar a inversa intervalar de $R$ no cotejo. Uma vez provadas $S^*WS\succeq M-eS^*S$ e $M\succeq hS^*S$, a compressão polinomial tem piso $h-e$. Se o débito original satisfaz apenas $\Delta\succeq-eI$, a transferência cobra $eL^*L$.

A S30 verifica um Schur de dimensão 400 que usa a majorante escalar afim da inversa. Para $a>0$, $\nu=\|R\|_F^2$, $h=9a/(10\nu)$, $b=a-h\nu>0$ e $0<x<\nu$, vale

$$
\frac1a+\frac{hx}{ab}-\frac1{a-hx}
=\frac{h^2x(\nu-x)}{ab(a-hx)}>0.
$$

Os autovalores de $R^*R$ estão estritamente nesse intervalo se (R) é inversível de ordem 612. A perda da majorante é estrita em qualquer direção em que o cruzado atue. A auditoria S38 encontrou recintos que excluem zero para entradas de ambos os cruzados brutos. A matriz (K400) permanece, sob suas hipóteses, um minorante histórico de Schur. A comparação física precisa da cabeça completa e do cruzado antes da eliminação. [Recibos históricos](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/replay/NUMERIA_V186S37/HISTORY.md) · [Prova S30](https://github.com/jbarumby/scicalc/blob/8ffa8460c06bce245d6680110699a99ece3f2bf4/NUMERIA_V186S30/PROOF_V186S30.md)

A imagem de $S$ é $E_{1000}+\operatorname{ran}U$. Fora de $E_{1000}$ as 12 condições $U^*f=0$ deixam pelo menos 38 direções independentes entre os 50 modos extras de $E_{1050}$. Uma perturbação autoadjunta de posto um apoiada em qualquer dessas direções preserva a antiga compressão e pode modificar o sinal na nova. Além disso, os momentos originais no espaço enriquecido são funções inteiras com frequência de suporte compacto e peso integrável. Pelo lema de Riemann–Lebesgue elas tendem a zero na reta. Uma combinação polinomial dessas funções no intervalo seria a função zero por continuação analítica. Subtrair suas projeções em $E_{600}$ preserva, portanto, o fato de que o espaço enriquecido histórico intersecta $E_{1050}$ exatamente em $E_{1000}$. As cotas métricas novas controlam a mudança geométrica. Para estender a positividade continuam necessários recintos físicos dos 50 modos e dos seus acoplamentos na forma comum.

## Insumos para o fechamento

O próximo cotejo deve verificar, lado a lado, (S^*WS) por forma ou por uma minoração comum, a montagem histórica anterior ao Schur e seu orçamento. A verificação precisa usar o mesmo polo, a mesma paridade, os mesmos nós GL144 e GL24 nos seus domínios, os mesmos sete pesos beta e o tratamento da borda 23 uma vez. Um débito de quadratura contínua, a perda de arredondamento de beta, as omissões discretas e o erro intervalar da acumulação são parcelas distintas. A entrada discreta da S27C está autenticada, mas ainda é preciso confirmar sua vinculação entrada por entrada ao operador e à cabeça com o fator V108 efetivamente usado.

A trilha da S37 identifica os artefatos 16841313445 (fator V108), 16018465470 (preparo completo da V97), 16710388903 (reconstrução V186-O), 17154072473 (soma bruta S27C) e 17155586836 (soma correspondente S29). O hash do J3600, artefato 16934648325, está verificado nesta etapa. Para a rota independente Birman–Schwinger continuam pendentes a decomposição S27B e os canais S28 associados ao mesmo operador. Para L3, permanece necessário o acoplamento físico certificado ao complemento infinito no corte 1050. Os limites métricos acima não fornecem uma estimativa desse acoplamento. [Inventário e hashes publicados](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/replay/NUMERIA_V186S37/HISTORY.md)
