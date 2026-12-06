# NUMERIA P93-V.92 — hardening exato e Schur direcional

## Estado da branch

Esta branch parte de `numeria-p93v91-precision-joint` no commit `6d5ce758a6cbddd3d90b4b388038900b971a74b6`. O run V91 preexistente `47595711254` foi reconsultado, concluiu com sucesso operacional em `e5d61ca148e749a4a72038ae8193897ae49d89f9`, e seus artefatos foram baixados, verificados pelo manifesto e preservados em `evidence/v91-completed-run/`. Em 24+12, ambos os espaços Gram refinados constam como certificados, mas o bloco de momentos falha o teste suficiente de congruência em todos os prefixos 4, 8, 12, 16, 20 e 24, nas duas paridades. O run não certifica a cabeça finita nem cruzamento; o sucesso do workflow só indica execução concluída. O run V91 posterior `47595750497` falhou no serializador da etapa de Gram, antes de produzir uma cabeça V91 final.

O traceback aponta para `str(Fraction)` em `NUMERIA_P93V88/gram.py`, ao exportar `source_interpolation_errors_exact`. CPython 3.12 recusa conversões decimais de inteiros acima do limite padrão de 4.300 dígitos. Isso é um limite de serialização, não evidência de falha numérica e não deve ser contornado reduzindo os 768 bits de Arb.

## Ajuste implementado

`exact_decimal.py` formata e lê inteiros em blocos decimais de até nove algarismos, sem ponto flutuante e sem alterar o limite global de conversão do processo. Frações permanecem no formato textual legado de `Fraction`: `n/d` para racionais não inteiros e `n` para inteiros. Portanto o ajuste não altera a matemática, o valor racional ou a forma do campo JSON. O parser inverso permite round-trip exato inclusive acima do limite do Python.

O produtor V88 usa o novo formatter somente nos campos racionais de saída. Os módulos e manifestos certificados da V89 foram restaurados ao estado original; `sha256sum -c NUMERIA_P93V89/SHA256SUMS` passou. Arquivos de resultados e certificados históricos não são reescritos.

## Escopo matemático e perdas

O código V91 ainda aplica um débito escalar uniforme à forma, com a expressão

`loss = (m + RANK) * (ordinary_GL_error + low_GL_error) + exceptional_interpolation_error + epsilon + outer_Schur_cap + pole_tail_error`.

O termo resultante é subtraído como `loss * I`. Isso preserva segurança se cada parcela tiver os limites documentados no código-fonte, mas uniformiza erro de quadratura, Schur exterior e contribuições localizadas por toda a cabeça. A parte estruturalmente suspeita para direções quase nulas é a conversão de cotas escalares para um débito isotrópico, incluindo os fatores de dimensão nas quadraturas. Os dados V91 de diagnóstico ainda não isolam quantitativamente as parcelas; os resultados do midpoint sem débito são diagnósticos, não certificados. Ainda não há base para declarar qual fonte numérica domina.

V92 adiciona um ledger que decompõe, no próximo replay, a expressão antiga nas parcelas `ordinary_GL * dimensão`, `low_frequency_GL * dimensão`, `exceptional_interpolation`, `epsilon_global_budget`, `exterior_schur_cap` e `pole_tail`, cada uma exportada como limite dyádico superior. O cálculo de `loss` usado na matriz permanece literalmente o mesmo; o ledger exige que a soma dos limites individuais domine o débito agrupado. Ele permite identificar quais termos escalares dominam, mas ainda não transforma nenhum deles em correção direcional de Loewner. A origem analítica interna de cada orçamento combinado (em particular a composição de epsilon e low-frequency GL) ainda precisa de separação adicional antes de alegar atribuição por símbolo, polo ou borda.

A investigação V92 deve substituir esse pagamento uniforme somente após obter cotas direcionais verificadas em ordem de Loewner. Se um erro simétrico `E` for provado como limitado por uma matriz positiva semidefinida `R` na ordem de Loewner (`-R <= E <= R`), então `H-R` é um minorante válido. Para uma decomposição `R = sum_j beta_j G_j + R_polo + R_borda`, cada `G_j` precisa ser provada PSD, os `beta_j` devem ser não negativos e todos os termos residuais precisam ter limites superiores rigorosos. Uma comparação de entradas, um midpoint ou a simples positividade de um bloco não prova essa relação matricial.

Para o complemento de Schur, a identidade a certificar é `H = [[A,C],[C*,B]]`, com `B > 0` e `A - C B^{-1} C* > 0`. Os limites de erro devem ser aplicados à matriz completa ou às congruências verificadas, nunca cobrar novamente uma perda já embutida em `A`, `B` ou `C`. O resultado continua sendo positividade da matriz finita específica; não equivale à extensão do suporte nem à positividade global de Weil.

## Evidência executada e pendente

Foram executados 14 testes em Python normal e otimizado. Eles cobrem compatibilidade do texto racional legado, round-trip exato acima de 4.300 dígitos, ledger do débito, integridade/hashes dos artefatos históricos e testes leves V88. Ainda não foi executada qualquer remontagem da cabeça V92, recomputação de Gram, ampliação a 64+12 ou piloto 200/400. Não há novo certificado de positividade nem cruzamento de 23 nesta branch.

A inspeção do run `47595711254` eliminou a necessidade de repetir esse cálculo, mas não isolou as fontes do débito escalar: o artefato V91 antecede o ledger V92. A próxima etapa numérica deve aguardar CI do serializer/ledger e preparar, antes de qualquer ampliação, uma auditoria direcional rigorosa separando GL ordinária, interpolação, débito excepcional, símbolo regular, polos, borda, Schur exterior e raios intervalares. A análise de Loewner deve evitar cobrar novamente erros já incorporados em `A`, `B` ou `C`. Não iniciar 16/20/24 ou 64+12 até documentar esses limites e verificar a estratégia de Schur; pilotos 200/400 seguem condicionados à certificação de ambos os setores em 64+12. Um teste inconclusivo não é negatividade da forma de Weil.

## Reprodução

Na raiz do repositório, `sha256sum -c NUMERIA_P93V92/SHA256SUMS` verifica os arquivos desta entrega e as modificações nos produtores. `sha256sum -c NUMERIA_P93V89/SHA256SUMS` verifica que o histórico V89 permaneceu intacto. `python -m NUMERIA_P93V92.run_tests --output NUMERIA_P93V92/results/test-results.json` reproduz os testes em modo normal e `-O`; as auditorias de evidência também podem ser executadas diretamente com `audit_completed_run` e `audit_prior_diagnosis`.
