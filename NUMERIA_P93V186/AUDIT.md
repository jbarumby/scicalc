# V186 — Ledger de auditoria

| Evidência | Cobertura executada ou herdada |
| --- | --- |
| Soma de acumulados | 40/40 reportadas em V185-M. A reprodução V181→V182 a partir do ZIP autenticado foi repetida nesta execução. |
| Grupos históricos | 150/711 reportados na cadeia V185. O índice V186 cobre 89 hashes de volumes e 711 chaves painel/início. |
| Painéis com C/D cotejados | 29/248 reportados, em 4.176 nós. Os cinco painéis adicionais da CI V185-M têm B/D autenticado e aguardam o cotejo original. |
| Recálculo cilíndrico V186 | Painéis 144 e 145 em 288 nós. Os 132.400 recintos B/D se sobrepõem aos do recálculo esférico, 132.388 têm a inclusão cilíndrica no recinto esférico e 132.378 têm extremos iguais. O cotejo com C/D do acervo histórico segue pendente. |
| D acumulado | Cotejo local dos dois checkpoints esféricos Arb de 124 painéis cada, em malha inteira. Todos os 5.000 recintos somados ficaram contidos no D acumulado autenticado da V182. |
| Prova GL144 | O runner usa a regra verificável da V185-G, que vincula 144 raízes e pesos, 288 momentos e 349 intervalos aos hashes canônicos da regra V123. |
| Schur e pisos físicos | O replay V182 reproduz as provas condicionais para \(23/8192\) e \(47/16384\). Uma busca em racionais melhora os pisos condicionais na métrica física. |

O replay independente de Binet a 768 bits verificou as envoltórias GL144 dos 349 painéis e 120 produtos Fourier–Legendre em seis nós. O replay não quadrático reavaliou as métricas, a borda e as parcelas escalares a partir das fontes fixadas. Os resultados de cada teste foram idênticos sob Python normal e otimizado. Os 53 testes locais de regressão, de checkpoints e de extremos diádicos passaram em cada modo. [GL144 e beta](analytic-gl144.json) · [Borda, métrica e escalares](analytic-nonquadrature.json)

O cotejo B/D dirigido tem recibos próprios para os dois painéis. A CI V186 aprovou o planejamento, a preparação autenticada, o recálculo e a consolidação. Os SHA-256 publicados do transporte e os recibos internos foram verificados e o ledger CI foi reproduzido localmente. [Painel 144](panel144-route-comparison.json) · [Painel 145](panel145-route-comparison.json) · [Recibos CI](first-ci-evidence.json)

O [resultado de D](cumulative-D-reference.json) verifica os checkpoints de uma avaliação esférica prévia, distinta do cotejo cilíndrico painel a painel. Os resultados da busca [theta](physical-theta.json) confirmam racionalmente pisos acima de \(3{,}78270127\times10^{-113}\) e \(1{,}16637034\times10^{-108}\). Os limites inferiores obtidos são aproximadamente \(3{,}78300889\times10^{-113}\) e \(1{,}16657878\times10^{-108}\). O intervalo racional de \(\theta\) tem largura \(10^{-12}\) para o minorante escalar. O extremo superior diz respeito à suficiência dessa construção. A prova usa a mesma cabeça V97/V122, geometria, fator e débitos como premissas.

O método de momentos da [prova](PROOF.md) usa \(RC\) para construir uma estimativa anisotrópica, preservando as direções fracas da cabeça. Sua aplicação ao R histórico em todos os recintos exige os bytes do fator. O plano, o índice e a redução preservam indicadores independentes para replay de acumulados, checkpoints, integrandos, GL144, orçamento analítico, identidade da cabeça, finitude por paridade, liberação, cruzamento e RH.
