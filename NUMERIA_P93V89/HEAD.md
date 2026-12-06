# Teste dirigido da cabeça reduzida

Seja $W$ a família das doze direções V88 em uma paridade e $G_{600}=L_{600}L_{600}^*$ sua Gram após remover os primeiros 600 modos de Legendre. A cabeça é testada em $U_{600}=Q_{600}W L_{600}^{-*}$. Como a família está no espaço de localização, a identidade contribui com $2I$ e o débito escalar do complemento da localização desaparece nessa compressão.

Denote por $O$ o débito ordinário com os fatores de Young da V87 e por $D_X$ o déficit refinado dos três blocos excepcionais. O código usa o símbolo regular assinado $K_T$ e a matriz dirigida de borda $\gamma ee^*$. A correção excepcional é

$$
B_X=U_{600}^*D_XU_{600}
+\eta^{-1}U_{600}^*D_X Q_{\mathrm{loc}}D_XU_{600},
\qquad \eta=1/16.
$$

$Q_{\mathrm{loc}}$ remove os primeiros 600 modos e as doze direções. O polo par é positivo, e o polo ímpar recebe sua cota inferior de sinal negativo. A norma da correção exterior de Schur, o erro escalar de borda e a quadratura entram uma vez na diagonal. Em $O$, o resto positivo das 33.574 células que ficaram fora da quadratura direta entra pela cota de traço. A congruência Arb a 512 bits verifica a positividade da cabeça inferior, com todos esses débitos. [Código da congruência](reduced.py) · [Certificado exato](reduced.json)

| Densidade no bloco 68 | Piso par | Piso ímpar |
| --- | ---: | ---: |
| Malha 1/1024 da V88 | 0,0265045166015625 | 0,0269622802734375 |
| Refinamento para 1/4096 | 0,028472900390625 | 0,0289306640625 |

## Acoplamentos e condição antes dos pilotos

Os acoplamentos do déficit excepcional incluem a Gram dirigida de $P_{600}D_XU_{600}$, entradas assinadas para os primeiros modos e a Gram da parte que cruza $Q_{\mathrm{loc}}$. O símbolo regular tem uma cota matricial cruzada proveniente do Gram de $s_{12}^2$. Para o débito ordinário, o operador cruzado $C_m=P_m O U_{600}$ satisfaz

$$
C_m^*C_m\preceq \|P_m O P_m\|\,U_{600}^*O U_{600}.
$$

A positividade de $O$ prova a desigualdade ao escrever $C_m=(O^{1/2}P_m)^*(O^{1/2}U_{600})$. Para a primeira norma, a energia de Riccati de $xj_n(x)$ dá $j_n(x)^2\le[x^2-n(n+1)]^{-1}$ na faixa ordinária. Somar os pesos $2n+1$ dos modos e depois as massas das células dá tetos de traço menores que 0,843, 3,381 e 7,662 para 200, 400 e 600 modos, em ambas as paridades. A segunda parcela usa a matriz ordinária assinada mais seu resto dirigido. [Cotas mistas](mixed.json)

A montagem futura deve preservar a mesma projeção de localização. Para um piloto $m\le600$, use $P_m\oplus U_{600}$. No corte maior, use $P_N\oplus U_N$ com $U_N=Q_NW L_N^{-*}$. As coordenadas da antiga base $U_{600}$ no novo espaço são

$$
Z=\begin{pmatrix} P_NQ_{600}W L_{600}^{-*}\\L_N^*L_{600}^{-*}\end{pmatrix}.
$$

Assim, os débitos da localização devem ser montados com $P_{600}+ZZ^*$ nas coordenadas completas. A rotina de mudança de base implementa essa inclusão. A etapa atual deixa pendentes os elementos assinados ordinários entre Legendre e os momentos e a cabeça conjunta. As cotas matriciais cruzadas são úteis para a transferência, mas ainda carecem de um complemento de Schur positivo para esse sistema. Por isso os pilotos ficam pendentes. [Mudança de base](basis.py) · [Derivação](AUDIT.md)

## Compromissos do orçamento

A malha 1/4096 reduz o débito excepcional com as mesmas direções. A densidade é dominada ponto a ponto pela V88, preservando a cota exterior antiga. Aumentar $\eta$ até o valor racional ensaiado reduz a correção excepcional por menos de $3\times10^{-9}$ e consome parte da reserva, por isso a cabeça reduzida publicada conserva $1/16$.

Também foram ensaiados fatores ordinários de 32 para 31 nos blocos 296 e 783. Para cada um, o aumento da cota exterior é majorado por $\|D_i\|/[30\cdot31]$ com a cota local V87. O novo teto comum fica abaixo de 1,957432 e as duas margens reduzidas continuam positivas após refazer o Schur exterior. O ensaio reduz o débito ordinário no espaço de localização. A comparação da cabeça inteira, que inclui o aumento do débito escalar fora desse espaço, permanece pendente. [Alternativa de Young](tradeoff.json)
