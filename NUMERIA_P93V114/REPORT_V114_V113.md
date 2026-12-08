# NUMERIA P93-V114 / V113 — auditoria do operador e gate residual

## Resultado executivo

A auditoria da fonte V97 não valida, para a implementação atualmente existente, a interpretação V114 como uma família de débitos excepcionais `R_m = η⁻¹ D_exc (I−Π_m) D_exc` com projetores aninhados `Π_600 ≤ Π_800`. `stable_joint` constrói um Gram comprimido `F_m* Qloc F_m` com `Qloc = I−P600−U600 U600*` fixo; não constrói um `D_exc` autoadjunto e uma família variável de projetores enriquecidos `Π_m`. O código executável também fixa `m=24`, e a malha arquivada usa 64 nós por bloco, não 128. Portanto o gate para 650+12 falha por incompatibilidade entre o operador idealizado e o operador da implementação, além da indisponibilidade dos blocos incrementais; nenhuma montagem 650+12 foi iniciada.

A identidade de diferença abstrata é válida sob as hipóteses indicadas. Se `D_exc=D_exc*`, `Π_600` e `Π_800` são projetores ortogonais e `range(Π_600) ⊆ range(Π_800)`, então

`R_600−R_800 = η⁻¹ D_exc (Π_800−Π_600) D_exc ⪰ 0`.

Isso não demonstra que tais operadores sejam os efetivamente usados por `stable_joint`. A operação `−action action*` da fonte é o sinal correto para subtrair o Gram do subespaço `U600`; não é, por si só, prova da identidade de débito variável acima. `η=1/16` aparece na proposta de débito; os escalares de erro `ed` e `ec` são devolvidos separadamente e somados uma vez ao débito escalar `loss` de `run()`. A cabeça V97 já incorpora o débito GL ordinário: o replay não o reaplica.

## Prova implementada V113

`NUMERIA_P93V114/v113.py` implementa o minorante para o complemento de Schur usando Arb com precisão máxima fixa em 768 bits. Para o fator `R` autenticado de V112 e cabeça V97 `H`, calcula apenas produtos associados:

- `C = R* B`;
- `TY = R* (H (R Y))`, sem materializar `T=R*HR` e sem nova fatoração;
- `E = C−TY`;
- `D−C*Y−Y*C+Y*TY−E*E/δ`.

Com `T⪰δI`, o erro da proposta satisfaz `E* T⁻¹ E ⪯ E*E/δ`; completando o quadrado, resulta o minorante acima para `D−C*T⁻¹*C`. A proposta `Y` deve ser fixa e exatamente diádica; o gate numérico conservador só retorna `certified` se o limite inferior de Gershgorin da matriz residual simetrizada for estritamente positivo. Caso contrário retorna `inconclusive_residual`. A função de produção exige os registros autenticados emitidos pelos loaders e confere linhagem, paridade e dimensões.

O fator V112 foi novamente autenticado pelo SHA-256 `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed`, ligado à cabeça V97 de `joint.json.gz`, run 47713210317 / commit `f0be347e9bf33ce37e1e094308253d61df189557`. São duas paridades de dimensão 612, com 187.578 entradas triangulares exatas por fator; os pisos `γ>0` arquivados são preservados e o gate usa `δ=γ/2`. A leitura da cabeça V97 confirmou, em Arb, 374.544 posições por paridade, intervalos finitos e sobreposição simétrica. Não houve recálculo de quadraturas, fatoração ou débito GL.

## Resultados por paridade e bloqueios

Os recintos arquivados do piso estão em `v112-baseline-replay.json`; eles são os pisos da congruência de base, não resultados de Schur incremental V113. Não há nos artefatos fornecidos os blocos `B`, `D` nem uma proposta `Y` real dos 50 modos novos. Assim, nenhum complemento de Schur incremental real foi calculado ou certificado, e não se afirma cruzamento 23, positividade global, ou qualquer resultado RH global.

A primeira extensão 650+12 permanece bloqueada por três pré-requisitos concretos: (1) reconciliação matemática entre o débito idealizado e o operador real `stable_joint`; (2) parâmetros/artefatos compatíveis com os 128 nós racionais por bloco requisitados (o arquivo fonte constatado usa 64); e (3) acoplamentos reais dos 50 modos novos, incluindo `B`, `D`, `Y`, métrica transportada e orçamento exterior `P3675+U3675`. Sem esses dados não há maneira de reutilizar com rigor as posições antigas e certificar a compressão incremental 600+12.

A branch preserva a cabeça histórica e não altera PR #122 ou os certificados V97, V98A, V108, V112. A workflow executa compilação e os quatro testes Arb em modo normal e `python -O`. Esta PR é uma implementação de infraestrutura/gate e relatório negativo de auditoria, não um certificado de expansão.
