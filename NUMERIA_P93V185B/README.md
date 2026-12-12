# NUMERIA P93–V185-B

Validação da transformação publicada na V142 e auditoria independente de parcelas do integrando GL144. Esta branch parte do último commit acessível do PR #125, que contém o relatório da V184. Na rodada pública inicial, a V185-A e os recintos originais estavam indisponíveis. Os arquivos históricos foram preservados.

O ZIP principal V182 foi recebido depois da rodada pública. O acumulado V181 recuperado coincide com seu SHA-256 histórico, e o elo V181→V182 foi reproduzido byte a byte. [Auditoria do ZIP e Schur condicional](V182_IMPORT.md)

A continuação refez o bloco D de ambos os setores para os painéis 110–114 e obteve pisos físicos condicionais mais fortes. [Recomposição independente e métrica física](V182_RECOMPUTATION.md)

## Coordenadas da V142

Para $R$ na malha $Q=2^{800}$ e os recintos de respostas na malha $S=2^{768}$, escreva $a_i\in[l_i,u_i]/S$ e $R_{ij}=r_{ij}/Q$. Para a coordenada $j$, some exatamente $\min(r_{ij}l_i,r_{ij}u_i)$ e $\max(r_{ij}l_i,r_{ij}u_i)$ e divida por $Q$, com piso e teto matemáticos. Usar um raio máximo por coluna também é válido e pode alargar o recinto. A versão com extremos dispensa uma escolha de ponto médio na malha quando $l_i+u_i$ é ímpar.

O acumulado V142 contém $C=R^\mathsf{T}B$. A transição converteu os dez painéis anteriores de $B$ para $C$ e acrescentou o $C$ direto do painel 109. Os 40 elos seguintes somam extremos de $C$ e $D$ na mesma malha, com conjuntos disjuntos de painéis e contexto comum. O verificador usa recibos normalizados. A admissão de cada recibo depende da autenticação dos bytes brutos e do conversor sem perda. Os testes de adição usam matrizes de controle.

## GL144

Para um painel de comprimento $d$, a elipse de Bernstein $\rho=4$ tem altura $15d/16$ e avança $9d/16$ além de cada extremidade. O símbolo estende a parte digama como a média de $\psi(1/4+iz/2)$ e $\psi(1/4-iz/2)$. O teste verifica a separação de polos e usa a recorrência para deslocar os argumentos à metade direita. Para $w$ deslocado, a integral de Binet dá o resto após $\log w-1/(2w)$ limitado por $1/(12\operatorname{Re}(w)^2)$, pois $|(w+iu)(w-iu)|\ge\operatorname{Re}(w)^2$. O produto das respostas tem cota $(2a/\pi)e^{2a|\operatorname{Im}z|}$ na base ortonormal. Uma envoltória $M$ dá erro em norma de operador de até $16dM/(3\cdot4^{288})$: a regra positiva é exata até o grau 287 e a integração e a quadratura têm massa $d$.

Os testes de integrando usam seis nós reconstruídos dos painéis 109 e 333. Comparam a digama com expansão e resto de Binet, e a recorrência esférica histórica com Bessel cilíndrica em Arb. São produtos Fourier–Legendre crus, com pesos e beta históricos. O replay do integrando enriquecido depende de $U,J,R$ e dos recintos V123 e V142.

## Insumos para o teste das 662 dimensões

- ZIP V142 e o predecessor V141, incluindo o $B$ original, o fator $R$ e os seis grupos do painel 109, com manifestos.
- Os 41 pares de ledger e soma C/D de V142 a V182, mais os incrementos originais dos 40 elos. O relatório V184 registra a conferência anterior da linhagem.
- Arquivo V123 da GL144, geometria V116, dados de momentos e o arquivo ou commit V185-A.
- Recintos V118/V122 para vincular o mesmo fator e a mesma cabeça ao Schur nas duas paridades.

A cota GL144 histórica já faz parte do orçamento da V97. Ela só deve ser vinculada à montagem após autenticar a mesma regra e normalização. O piso nas coordenadas precondicionadas é diferente do piso na métrica física $\operatorname{diag}(R^\mathsf{T}R,G)$. A auditoria não promove indicadores de certificação.

## Resultados executados

O GitHub Actions validou o envelope em 349 painéis e 120 produtos crus em seis nós reconstruídos a 768 bits. Quatro testes passaram em cada modo de Python, incluindo as 40 adições de controle e a rejeição de um extremo adulterado. Os JSONs normal e otimizado coincidem, SHA-256 `9f3b6a785fc49cda95ef2e31ce22e4b6c6dcb4597f480aafbc3b664a354ef273`. O JSON registra os 40 hashes publicados dos incrementos e os painéis associados. [Resultado](results.json) · [CI](https://github.com/jbarumby/scicalc/actions/runs/48923854240)

Os vínculos entre os hashes de acumulados conferem em 39 elos publicados. O relatório da V143 registra a conferência do arquivo V142 e o da V184 registra a conferência dos 40 elos de bytes em outra execução. As 40 somas de extremos originais continuam por reproduzir.

## Primeiros arquivos a recuperar

| Origem | Arquivo | SHA-256 publicado |
| --- | --- | --- |
| V141 | Soma B/D anterior à transição | `bdb1445f786564d5de835b042184c037969b2d9c91632fb1cecaf1dadb31b8c0` |
| V142 | `NUMERIA_P93V142_CONGRUENCIA_DIRETA.zip` | `fbd0e9ec48cf008c7d14090414b5670615af23499441af8681b9c63c08d5a0c8` |
| V142 | `final/sum-CD.json.gz` | `268797b59cec1405daa69692cee6a15136705ca23b7adffad18abd705add90ee` |
| V142 | `final/panel109.json.gz` | `a7cc7e4345b4e41a4f0a9cd3ae4e6e00874ede0596d2cca0973db33275e3c691` |
| V108/V140 | `v108-reusable-congruence.json.gz` | `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed` |
| V123 | `gl144.json` | `492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5` |

O replay histórico precisa checar os conjuntos exatos de nós e painéis. O incremento V175 pula o painel 150, já no acumulado inicial. Na migração V142, verifique a inclusão do recinto direto antes da soma, pois métodos conservadores distintos podem devolver extremos diferentes. Da V143 em diante, some os extremos exportados sem reaplicar a congruência.
