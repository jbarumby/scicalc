# Métrica, borda, polo e perdas na extensão 650+12

Escreva $A_0=[P_{600},U_{600}]$ para a síntese isométrica da cabeça antiga e $\Pi=A_0A_0^*$ para o projetor físico fixo. Tome $F$ como as 50 novas colunas de Legendre, $J=F^*U_{600}$ e $V=(I-\Pi)F$. As novas respostas são $V^*k_t=F^*k_t-JU_{600}^*k_t$. A métrica é $G=V^*V=I-JJ^*$, e $A_0^*V=0$. Depois da congruência V120 a métrica conjunta é $\operatorname{diag}(R^*R,G)$.

## Métrica verificada nos recintos publicados

A V183 autenticou responses.json da V126, publicado na V127. O arquivo vincula os recintos de $J$ de dimensão $50\times12$, em malha diádica $2^{-768}$, à geometria V116 e à Gram histórica. A maior soma absoluta por linha de $J^*J$, calculada com Arb, dá limite superior para $\|J\|^2$. Os autovalores não nulos de $JJ^*$ e $J^*J$ coincidem. Assim, $0{,}9669I\prec G\preceq I$ no setor par e $0{,}9618I\prec G\preceq I$ no ímpar. Os valores diádicos mais precisos aparecem no verificador. A vinculação do acumulado da V182 a essa geometria ainda depende dos arquivos de execução. [Respostas V126 publicadas na V127](../NUMERIA_P93V127/evidence/responses.json)

## Componentes fora de quadratura

- **Débitos ordinário e excepcional.** Os dois termos finitos históricos têm a forma $\Pi A\Pi$. Por $\Pi V=0$, seus blocos cruzado e novo são exatamente nulos. Isso vale também para a complementação excepcional $\eta^{-1}\Pi D_X(I-\Pi)D_X\Pi$, com o mesmo $\eta=1/16$. O bloco antigo preserva seus débitos.
- **Identidade e reserva.** A forma $2I-c_p(I-\Pi)$ contribui $(2-c_p)G$ ao novo bloco e zero ao cruzado. No orçamento refinado, $c_p=c_{\mathrm{ord},p}+\rho_4+\eta$. Os valores exatos são recuperados da V87 e conferidos no replay histórico. Usar o máximo das duas paridades aumenta o débito ímpar em cerca de $5{,}52\times10^{-5}$ em relação a seu valor próprio. [Orçamento V87](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V87/moment_budget.json)
- **Polo.** A V97 usa um polo de posto um com sinal $2(-1)^p$ e vetor truncado a $P_{600}$. O vetor está em $\operatorname{Ran}\Pi$, portanto a aproximação histórica tem blocos cruzado e novo nulos. A carga escalar histórica já compensa o truncamento pelo limite $4\sqrt{5t}+2t$, com $t=16/(1200!)^2$. Não há um segundo termo a cobrar pela mesma aproximação.
- **Perdas escalares.** Para repetir o minorante V97, extraia $\ell_p$ de loss_before_ordinary_upper_dyadic no preparado autenticado. Os dois valores foram extraídos após autenticar o artefato V97; os recintos exatos estão em [v97-prepared-loss.json](v97-prepared-loss.json). O bloco novo recebe $-\ell_pG$ e o cruzado recebe zero. O escalar reúne os restos analíticos GL144 regular e direcional, erro excepcional, $\varepsilon$ de borda, débito externo de polo e resto do polo. O erro GL24 ordinário já pago na cabeça antiga pode ser estendido como perda apoiada em $\Pi$, logo não precisa de nova carga em $V$. A aproximação GL144 histórica continua com seu erro global, mesmo quando alguns de seus painéis discretos recebem cobrança de omissão. [Montagem V97](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V97/pilot.py)

## Uma cota para a borda faltante

Se $e$ é o kernel de avaliação na borda e $a_e=\gamma+b_{\rm edge}$ é o coeficiente de posto um da V97, defina $x=R^*A_0^*e$ e $y=V^*e$. Os termos faltantes são $-a_e xy^*$ e $-a_e yy^*$ para o cruzado e a diagonal, respectivamente. Na convenção da V97, $\|e\|^2\le\Omega/\pi<48\,000\,000$. Portanto, mantendo a borda no bloco antigo,

$$
 \|\Delta_{\rm borda}\|\le
 a_e\bigl(\|x\|\|y\|+\|y\|^2\bigr)
 \le a_e\,48\,000\,000\,(\|R\|+1).
$$

Com $\Omega=150\,000\,000$, a série racional para os logaritmos dá $\gamma<2{,}005\times10^{-76}$. A V93B usa exatamente $b_{\rm edge}=\gamma^2(48\,000\,000)/(w\mu)$, $w=1/1024$, onde $\mu$ é o piso exterior compartilhado com os coeficientes direcionais. A reexecução opcional com a fonte V97 autenticada confere também o arredondamento histórico de $\gamma$, $b_{\rm edge}$ e a cota de $\varepsilon$. O modo independente, sem a fonte V97, conserva como premissa a compatibilidade do coeficiente dirigido histórico com esse teto. Sob $\|R\|\le10^{57}$, a cota conjunta é inferior a $10^{-11}$. A autenticação e o novo cálculo dessa norma de $R$ dependem de seu arquivo. O teto pode substituir os elementos faltantes de borda em uma prova por perturbação, com uma única cobrança na métrica precondicionada. [Orçamento exterior V93B](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V93B/joint.py)

Se $C_{\rm GL},D_{\rm GL}$ denotam a soma entregue pela V182, a cabeça parcial tem bloco cruzado $C_{\rm GL}$ e bloco novo $D_{\rm GL}+(2-c_p-\ell_p)G$. Para recuperar a forma suficiente, inclua uma vez a borda faltante (direta ou por cota), as omissões GL e qualquer ponte beta aplicável. Compare os blocos com a candidata autenticada na mesma geometria e com o mesmo $R$. Só então execute o Schur deslocado. Os recintos publicados da métrica e o teto condicional de borda ficam disponíveis enquanto o acumulado da V182, o fator e a aplicação das perdas históricas ao operador V182 não estão vinculados ao teste final.

    python -m NUMERIA_P93V183.assembly
    python -m NUMERIA_P93V183.assembly --historical-v97
    python -m unittest NUMERIA_P93V183.test_assembly
