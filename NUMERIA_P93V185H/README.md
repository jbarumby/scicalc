# NUMERIA V185-H — 5 painéis completos cotejados

CI de origem: 48997813399, branch V185-G. Foram autenticados os cinco artefatos, a regra GL144 (144 raízes, 144 pesos, 288 momentos, 349 painéis), os 15 grupos históricos e o fator original R. A recomposição de C usa GMP e extremos assinados na malha exata 2^-1024 para B e 2^-800 para R. Todos os extremos dos B/D novos e da rota anterior cabem em 2^-1024 (expoente mínimo -817 nos cinco painéis). A malha de saída é 2^-1824. Os dados e verificadores locais são distribuídos em pacote separado.

| Painel | C contidos | C sobrepostos | D contidos |
|---|---:|---:|---:|
|110|20086|61200|5000|
|111|25679|61200|5000|
|112|32540|61200|5000|
|113|34664|61200|5000|
|114|36455|61200|5000|
|total|149424|306000|25000|

Nenhuma disjunção. 1.129.920 avaliações de Bessel registradas no CI (incluindo preparação repetida da base), 720 nós GL144. 1.070.695 avaliações a 1536 bits e 59.225 a 3072 bits. A sobreposição não substitui a prova de identidade e as premissas analíticas. O replay usa Bessel cilíndrica independente mas ainda reutiliza as fórmulas da base e do núcleo do runner V185B. Não há validação integral dos 248 painéis ou da forma final de dimensão 662. Todos os flags de liberação permanecem falsos.

Próximo lote: painéis 115–121, com checkpoints originais V181 disponíveis. A CI remota produz B/D, não C com o fator original; a comparação local posterior é obrigatória.
