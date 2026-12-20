# S42 — Cotejo da geometria histórica J3600 e J400

Recuperei o artefato GitHub Actions 16934648325 e conferi
os SHA-256 do transporte e do membro J3600.json. O nome
J3600 designa o corte total, com 3000 linhas suplementares
por paridade após as primeiras 600 e doze colunas de momentos.
O cabeçalho vincula os nós e o Gram refinado ao mesmo ZIP
preparado V97 usado na S37. Ambos os hashes internos foram
recalculados e coincidiram.

O verificador usa a escala inteira $2^{-768}$ da S30.
Para cada extremo diádico do J3600, ele arredonda para baixo
ou para cima na direção correspondente. Em seguida analisa
os dois membros canônicos NMRD1 do ZIP portátil S27C.
**Todos os 9.600 recintos derivados do prefixo J3600 estão
contidos nos correspondentes recintos portáteis J400**.
Os extremos diferem em todas as entradas e nenhuma está
disjunta. Isso vincula o orçamento de geometria da S30 ao
recinto mais largo auditado na S38. O código também recalcula
os pisos de $I-J^*J$ em aritmética inteira de escala
$2^{-1536}$. Os mesmos pisos valem para $G_{400}=I-JJ^*$,
pois as matrizes têm os mesmos valores singulares não nulos
de $J$ ao quadrado e as dimensões extras de $G_{400}$
têm autovalor um. Os pisos para J3600 excedem 0,7863681692 no
par e 0,7835292326 no ímpar. O ganho na cota de Gershgorin é
da ordem de $10^{-180}$, e a contribuição principal desta
auditoria é a ligação de proveniência.

O vínculo verificado é de recintos **geométricos**. A
identidade física da S30 ainda exige uma definição comum,
devidamente autenticada, da cabeça histórica, dos cruzados
e do fator $R$, incluindo fases, pesos, polos e perdas
na mesma métrica. $K400$ é um minorante de Schur que já
eliminou a cabeça superior histórica. O cabeçalho do J3600
retém a condição de operador pendente. O complemento
$Q_{1050}$ da S42 pertence à rota física e usa a geometria
da S41. O resultado acima não substitui essa distinção.

A busca remota por referências S39 e S40 ANGULAR foi refeita
e não retornou novos commits ou branches identificáveis.
Esta etapa continua a partir do commit S41 publicado.

[Artefato J3600](https://github.com/jbarumby/scicalc/actions/runs/49655951573/artifacts/16934648325) ·
[Recintos e hashes](HISTORICAL_GEOMETRY.json) · [Verificador](geometry.py)
