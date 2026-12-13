# V186-F — Insumos e condições pendentes

| Insumo | SHA-256 ou identificação | Uso |
| --- | --- | --- |
| Fator diádico original V108 | `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed` | Reproduzir exatamente $C_o=R^T B_o$, aplicar os recintos históricos de $C$ à cabeça na mesma coordenada e conferir os pisos da V186-C. |
| `V116/geometry.json` | `d06551f9852ace7d664244549e08bab5af972821559c7993282f4a7685234c03` | Vincular as entradas originais da geometria ao $J$ e às respostas publicados. |
| `V122/head-replay.json` | `952a09ab8f349cdf3eabb712b2551c6fbd20d92f52dfa18e101052d92123ece3` | Reproduzir a identidade histórica entre a cabeça e o fator usados na montagem V182. |
| `NUMERIA_P93V186E_NORMAS_DIRETAS_OMISSOES.zip` | `62b74d00ee38d5be4abde3616c08614605a1249a2a90d14cbfaba5b914e9f86b` | Conferir os recintos transformados V186-E e os extremos racionais originais dos débitos publicados. |
| `NUMERIA_P93V186C_RESIDUAL_CABECA_COMPLETA.zip` | `7e11943f5aa734f53f9107945333fd49ba0e7d1bb3a9f1f89fe4eb558697aabd` | Reproduzir os testemunhos históricos na mesma coordenada. |
| Volumes dos grupos de 167–186 e demais pendentes | 89 hashes publicados com os respectivos painéis, incluindo os volumes já conferidos em etapas anteriores | Cotejar os 20 novos painéis com os recintos históricos e avançar dos 285 grupos reportados para os 711. [Índice histórico](../NUMERIA_P93V186/historical-groups.json) |

Os sete artefatos do CI da V186-D/E contêm recintos brutos B/D, a regra e recibos. O catálogo de Actions consultado e os arquivos montados no ambiente forneceram os hashes acima e os B/D novos. Os bytes dos insumos da tabela continuam necessários para repetir a prova na mesma coordenada histórica. Usar um novo fator é matematicamente possível quando se remonta $C$ de $B$ para todos os painéis e se refaz o teste com a mesma cabeça física. Essa rota tem escopo próprio.

A liberação finita exige o vínculo de todas as parcelas com um único operador, a aplicação de cada débito uma vez e a certificação dirigida da matriz em ambas as paridades. O cruzamento tem condições exteriores adicionais. A auditoria dos 20 artefatos do CI verifica os recintos brutos e a consolidação. Sua comparação com os originais ainda depende de $R$ e dos volumes.
