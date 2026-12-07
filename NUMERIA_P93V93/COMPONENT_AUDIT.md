# Auditoria de componentes e dependência intervalar P93-V93

## Síntese executiva

A análise é de artefatos históricos e pós-processamento exato; não executa replay de montagem ou cálculo matricial pesado. A auditoria final reexecutável usa no máximo 768 bits. Dos nove componentes pedidos, `ordinary_debit` é o único com intervalos próprios arquivados que permitem métricas comparáveis V90/V91. Essa variação observada **não identifica a causa** do alargamento no bloco final 12×12 de momentos.

A auditoria exata do bloco final encontra, por paridade, crescimento de aproximadamente `4.82×10^12` no maior raio entre V90 e V91. Para as 2.592 posições da matriz ordinária na subbase comum 36×36 (duas paridades), 1.440 pares de intervalos sobrepõem sem cota de quadratura adicional e **2.592/2.592** sobrepõem após expansão pelo limite uniforme por entrada arquivado. Isso sustenta compatibilidade entre os recintos do débito ordinário nessa subbase, não igualdade de resultados pontuais, causalidade, margem de positividade ou certificação do bloco de momentos.

## Raios exatos do bloco final 12×12

Os raios são meias-larguras dos endpoints dyádicos arquivados em `head_lower_intervals`; as somas de quadrados das meias-larguras são racionais exatas. A raiz de Frobenius é dada também como majorante dyádico superior a 768 bits. Os decimais abaixo são apenas aproximações de leitura.

| Paridade | V90 raio máximo | V91 raio máximo | Fator V91/V90 |
|---|---:|---:|---:|
| par (0) | `1.22219272814522020905587e-14` | `5.89036426390521228313446e-2` | `4.81950524517056586830301e12` |
| ímpar (1) | `7.54532117355864452275596e-15` | `3.63468453288078308105469e-2` | `4.81713693728233344814952e12` |

O arquivo `results/interval-dependency.json` guarda os numeradores/expoentes dyádicos exatos de cada máximo, as somas de quadrados exatas, majorantes superiores de Frobenius, hashes dos artefatos, contagens de sobreposição e a conclusão causal negativa. Os artefatos V90/V91 não arquivam decomposição por fonte da cabeça 12×12; por isso não há raio máximo por componente, norma de erro por componente ou margem inferior pós-congruência atribuível a cada um dos oito componentes restantes.

## Checagem das 2.592 entradas ordinárias

O mapeamento é V90 `[0:24] + [64:76]` para V91 `[0:36]`, aplicado às linhas e colunas de cada paridade; cada submatriz comparada é 36×36. Os dois runs têm a mesma largura exata e rank de momentos 12. Os códigos históricos V90/V91 usam a mesma função de preparação de momentos de V89 e o mesmo artefato Gram V88 como fonte matemática. V91 recalcula uma representação Gram refinada da mesma fonte; o auditor V93 verificou exatamente a sobreposição de 576/576 entradas nas quatro matrizes Gram de 12×12 (duas paridades × dois cortes), além das identidades do contexto-fonte. Assim, a mudança de precisão não define um novo subespaço de momentos.

A semântica de `entry_error_upper_dyadic` foi verificada nos artefatos e nos produtores dos dois runs: é a cota uniforme por entrada para o erro da quadratura composta GL positiva, não uma cota de norma matricial. Os produtores exportam também `full_mixed_entry_intervals`, construídos adicionando essa mesma cota a cada entrada retangular. A fórmula do código usa o limite da derivada do produto de duas funções normalizadas e a exatidão polinomial de GL; os registros de ambas as versões coincidem com essa cota. O auditor compara a matriz ordinária sem padding e, separadamente, expande **cada** intervalo por sua respectiva cota por entrada antes de testar interseção. Resultado: 720/1.296 posições por paridade antes do padding e 1.296/1.296 depois; total 1.440/2.592 e 2.592/2.592, respectivamente.

Isso não prova compatibilidade de outras parcelas (excepcional, símbolo, polos, borda ou Schur), nem permite atribuir-lhes a amplificação do bloco final. As normas e configurações globais também diferem (V90: 512 bits, 64 modos e GL8; V91: 768 bits, 24 modos e GL12), portanto comparações de normas agregadas não estabelecem causalidade.

## Auditoria dos nove componentes

| Componente | Métrica V90/V91 isolável? | Limite do que os dados permitem afirmar |
|---|---:|---|
| `projected_gram` | Não | Há quatro setores projected em V91; não há contrapartida isolada V90. Os pisos Gram positivos salvos não são margem da cabeça conjunta. |
| `inverse_cholesky` | Não | Fatores/inversas intervalares e raios próprios não são exportados por versão. |
| `ordinary_debit` | Parcialmente, sim | Há matrizes completas e uma cota de quadratura uniforme; métricas próprias do bloco misto estão em `results/component-audit.json`, e a compatibilidade da subbase comum foi reavaliada acima. Margem pós-congruência não isolável. |
| `exceptional_direct` | Não | V90/V91 não exportam parcela/intervalos segregados; dados V89 não são substitutos. |
| `exceptional_localized_correction` | Não | Não há ledger por fonte ou intervalos próprios dessas versões. |
| `regular_symbol` | Não | Orçamentos globais não isolam a parcela regular. |
| `poles` | Não | A cota de cauda não é norma de erro total nem raio intervalar do componente. |
| `border` | Não | Vetor e orçamento não são exportados separadamente. |
| `exterior_schur` | Não | Gates e Schur salvos são agregados; não expõem majorante matricial por fonte. |

Para cada componente sem intervalo exportado, “não isolável” significa ausência de evidência segregada, não zero, falha numérica ou defeito certificado. Os diagnósticos Gram V91 disponíveis tampouco são usados como margem de positividade da cabeça conjunta.

## Interpretação e próxima prioridade

A constatação quantitativa é: **o bloco final de momentos está muito mais largo em V91; a causa da amplificação permanece não identificada**. A mudança observada no débito ordinário não prova a causa, e a compatibilidade da matriz ordinária não prova estreitamento de outros termos. Em particular, os artefatos existentes não permitem separar perda de correlação em `Q_loc = I − P600 − U600 U600*`, dependência do inverso de Cholesky, correção localizada excepcional, símbolo/polos/borda, e expansão no Schur.

Próximo teste de menor risco: instrumentar, sem recalcular a cabeça completa, ledger componentwise para as duas paridades e somente o bloco 12×12, mantendo intervalos correlacionados até a congruência. Exportar separadamente Gram projetada, transformação inversa de Cholesky, débito ordinário, débito excepcional direto, correção localizada, símbolo regular, polos, borda e Schur exterior; para cada um registrar raio máximo, Frobenius dos raios, cota de erro e contribuição direcional. Só então testar alternativas de `Q_loc` e o majorante Loewner direcional do Schur. Não escolher automaticamente mais nós nem ampliar dimensões antes dessa decomposição.

## Estado de certificação

- O auditor V93 não inicia `low_joint`, `exceptional_joint`, reconstrução da cabeça, pilotos 200/400 ou gate novo. Nenhuma montagem pesada foi iniciada nesta etapa.
- A certificação anterior dos espaços Gram não certifica a cabeça finita, o bloco de momentos conjunto ou cruzamento. Em V91 os gates do bloco de momentos permanecem inconclusivos; isso não prova negatividade.
- Não se declara cruzamento de 23, extensão global de positividade ou Hipótese de Riemann global. A Hipótese de Riemann permanece em aberto.
- O auditor valida os manifests de entrada V90/V91 e o hash de ligação `joint-schur.json` → `ordinary-signed.json`; o manifesto SHA-256 V93 cobre os arquivos desta auditoria e o workflow independente.

## Observação de conformidade de precisão

Durante a depuração inicial, uma checagem escalar auxiliar da fórmula da cota GL foi executada uma vez em Arb a 1.536 bits, acima do teto solicitado. Esse resultado foi descartado; não foi usado em matriz, replay ou conclusão. O auditor final foi limitado a recusar entradas acima de 768 bits e a checar a cota nos bits arquivados (512 para V90, 768 para V91); resultados e workflow foram regenerados dentro desse teto. O JSON marca explicitamente a checagem inicial descartada para que o desvio não seja ocultado.
