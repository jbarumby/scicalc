# V186 — Ledger de auditoria

| Evidência | Cobertura executada ou herdada |
| --- | --- |
| Soma de acumulados | 40/40 reportadas em V185-M. A reprodução V181→V182 a partir do ZIP autenticado foi repetida nesta execução. |
| Grupos históricos | 150/711 reportados na cadeia V185. O índice V186 cobre 89 hashes de volumes e 711 chaves painel/início. |
| Painéis com C/D cotejados | 29/248 reportados, em 4.176 nós. Cinco painéis adicionais da CI V185-M têm B/D e aguardam o cotejo original. |
| Recálculo cilíndrico V186 | Painel 144 com 144 nós. 66.200 inclusões B/D diante do recálculo esférico. O cotejo com C/D do acervo histórico segue pendente. |
| D acumulado | Cotejo local dos dois checkpoints esféricos Arb de 124 painéis cada, em malha inteira. Todos os 5.000 recintos somados ficaram contidos no D acumulado autenticado da V182. |
| Prova GL144 | O runner usa a regra verificável da V185-G, que vincula 144 raízes e pesos, 288 momentos e 349 intervalos aos hashes canônicos da regra V123. |
| Schur e pisos físicos | O replay V182 reproduz as provas condicionais para \(23/8192\) e \(47/16384\). Uma busca em racionais melhora os pisos condicionais na métrica física. |

O [resultado de D](cumulative-D-reference.json) verifica os checkpoints de uma avaliação esférica prévia, distinta do cotejo cilíndrico painel a painel. Os resultados da busca [theta](physical-theta.json) confirmam racionalmente pisos acima de \(3{,}78270127\times10^{-113}\) e \(1{,}16637034\times10^{-108}\). Os limites inferiores obtidos são aproximadamente \(3{,}78300889\times10^{-113}\) e \(1{,}16657878\times10^{-108}\). O intervalo racional de \(\theta\) tem largura \(10^{-12}\) para o minorante escalar. O extremo superior diz respeito à suficiência dessa construção. A prova usa a mesma cabeça V97/V122, geometria, fator e débitos como premissas.

O método de momentos da [prova](PROOF.md) usa \(RC\) para construir uma estimativa anisotrópica, preservando as direções fracas da cabeça. Sua aplicação ao R histórico em todos os recintos exige os bytes do fator. O plano, o índice e a redução preservam indicadores independentes para replay de acumulados, checkpoints, integrandos, GL144, orçamento analítico, identidade da cabeça, finitude por paridade, liberação, cruzamento e RH.
