# Proveniência histórica para a V183

A V182 está no commit `dd3f7cc6246277875b19bb3e1c4fb8101f888a58`, na branch `numeria-p93v127-panel0-evidence`. Esse commit acrescentou `NUMERIA_P93V182/README.md`, cujo blob Git é `b4fd43ce86c4b743eb3407c506fcf4d6da389bdf` e cujo SHA-256 é `8b31135994aa68016ceb0a1ccadf74c11810c1b814f3b8c706ab8c96d255cef6`. A árvore completa contém o relatório da V182. Os arquivos da montagem, do ledger e dos checkpoints são descritos como locais. A consulta do GitHub Actions para essa branch retornou zero execuções. [Commit da V182](https://github.com/jbarumby/scicalc/commit/dd3f7cc6246277875b19bb3e1c4fb8101f888a58) · [Relatório V182](../NUMERIA_P93V182/README.md)

A sequência de 39 transições de V143 até V182 conserva os hashes das somas e dos ledgers entre etapas. A V182 registra 248 painéis montados e 101 omissões condicionais. A partir dos índices publicados, recalculei a partição disjunta abaixo. A verificação usa exclusivamente os relatórios. [V135](../NUMERIA_P93V135/README.md) · [V141](../NUMERIA_P93V141/README.md) · [V182](../NUMERIA_P93V182/README.md)

| Condição | Índices a partir de zero | Total |
| --- | --- | ---: |
| Omissão analítica | 0–92 e 96–97 | 95 |
| Omissão localizada na regra discreta | 103–108 | 6 |
| Montagem declarada | 93–95, 98–102 e 109–348 | 248 |

A soma 248 + 95 + 6 = 349 confere a cobertura declarada. O sinalizador `regular_coverage_complete` permanece falso na V182. As larguras dos recintos publicados medem a montagem discreta. A montagem da matriz candidata completa ainda depende dos débitos finais e da comparação com a candidata histórica. [Escopo V182](../NUMERIA_P93V182/README.md)

## Insumos identificados

Os relatórios publicam os hashes abaixo. Os bytes correspondentes seguem indisponíveis nas fontes consultadas. Os relatórios identificam os dois ZIPs de checkpoint pelos intervalos de painéis e pelos hashes, sem registrar seus nomes de arquivo. [V181](../NUMERIA_P93V181/README.md) · [V182](../NUMERIA_P93V182/README.md)

| Insumo | SHA-256 publicado |
| --- | --- |
| `NUMERIA_P93V182_MONTAGEM_DISCRETA_COMPLETA.zip`, 24.041.102 bytes | `a1014e7a55be84050e3ebe2519d4bc2a64d13beb729f04ad078f65624553a1c3` |
| Checkpoint V182, painéis 110–112 | `da48ec34930be71c0217fba0fe11f792a87ebf67a6b8547c1d33c8e112476b43` |
| Checkpoint V182, painéis 113–114 | `d6ac51443239b1d20b1f44cf3f15e68050104bdd60a872c1b845545d9cd42c88` |
| `NUMERIA_P93V181_BANDA1_PARCIAL.zip`, 24.064.743 bytes | `f668861ed876abd3c18b17da689dd920a86f5907a684b3873f41f6fb71a466fd` |
| `NUMERIA_P93V143_PAINEIS_FINAIS.zip` e seu `direct.py` | `a693b5601f2bf46116b94a1866c6f3e8874a4e47093003e6a7ae34b7799c8f08` e `b43aa1b4dd11b2fec39a72c54858ca4457b1261b22778463d305799965aa5a47` |
| V108 `v108-reusable-congruence.json.gz` | `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed` |
| V117 `budget.json` | `0b9e747ba9515a33f24fafd345b65ff6e70e8aa748aaad1e4a14a9cc51f4d868` |
| V120 `joint-floor.json` | `e68ce85d5b376ccc8d03a250ab67fa8af6bbe8161a2c58ce0ba10bb2d0bab33c` |
| V122 `head-replay.json` | `952a09ab8f349cdf3eabb712b2551c6fbd20d92f52dfa18e101052d92123ece3` |
| V123 `gl144.json` | `492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5` |
| V124, registro do símbolo bruto | `e5cbe8683f567a17323869d5b0bee1242637e96c810ea2fc454b1a5adca0e453` |
| V133 `bridge.json` | `84d1924da7be2cd40f487d9464ef1a8344673b09f5280a1cbdeb5a533d50e31c` |

A fonte candidata V118, o replay V122 e o vínculo das parcelas finais com a matriz V182 continuam por autenticar. A V182 remete aos seus arquivos `consolidate182.py` e `test_v182.py` sem fornecê-los no commit. Pesquisei a árvore completa da branch, releases, o catálogo de artefatos do Actions, arquivos anexados ao ambiente e o site do projeto. O GitHub Pages usa `main:/`, e os caminhos consultados para V118, V122 e V182 retornaram HTTP 404. A busca específica no conector Pages/Spaces da conta ficou sem registros do projeto. [GitHub Pages](https://jbarumby.github.io/scicalc/) · [V132, insumos históricos](../NUMERIA_P93V132/README.md) · [V143, núcleo direto](../NUMERIA_P93V143/README.md)

## Reproduções públicas executadas

Autentiquei os três arquivos públicos da cadeia racional V129–V130, executei o verificador em Python normal e em modo otimizado e comparei os resultados byte a byte com `v130-rational-results.json`. Os dois resultados têm SHA-256 `91eb607cf8d6f3b7e89369086c4728092f78fff2f744791e354b7fc67ba1a532`. Os testes condicionais desse programa incluem a cota de cauda conservadora anterior à política de omissão adotada na V182. [Relatório V130](../NUMERIA_P93V130/README.md)

```bash
out=$(mktemp -d)
sha256sum NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json \
  NUMERIA_P93V130/verify_v130_rational.py NUMERIA_P93V130/v130-rational-results.json
python NUMERIA_P93V130/verify_v130_rational.py \
  --beta-json NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json --output "$out/normal.json"
python -O NUMERIA_P93V130/verify_v130_rational.py \
  --beta-json NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json --output "$out/optimized.json"
cmp "$out/normal.json" NUMERIA_P93V130/v130-rational-results.json
cmp "$out/optimized.json" NUMERIA_P93V130/v130-rational-results.json
```

Também calculei em frações exatas as sete inclusões dos coeficientes nos recintos MPFR, a igualdade das sete expressões \(441g_j/(w_j\beta_j)>0\) e a soma dos pesos de Young com o complemento \(2/1024\). A sensibilidade ponderada por banda \(4\sum_j S_j\delta_j(10^{57}+1)\) fica estritamente abaixo de \(10^{-214}\). Sua aproximação é \(9{,}164835501531512\cdot10^{-215}\). Esse limite pressupõe as mesmas respostas, bases e pesos GL da candidata. [Coeficientes recuperados](../NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json) · [Ponte V133](../NUMERIA_P93V133/README.md)
