# Auditoria da M104R4 e extensão matricial

## Integridade e reprodução

Os três volumes de cada arquivo foram conferidos por tamanho e SHA-256
contra manifesto_transferencia.json. A concatenação em ordem 01 a 03
produziu os hashes externos fornecidos anteriormente.

| Arquivo | SHA-256 |
|---|---|
| NUMERIA_V186_M104R4.zip | `42589782ee54b2969dacce87efe84e5af9864efa6d8a578f04b5f3fce523bbb3` |
| NUMERIA_V186_M104R4.patch | `ac1e6ce020b3e8370c393ad71c292a46b53f9dd3cba6f40d757022ef8f87718d` |

O patch aplicado em pasta vazia coincide com os 35 arquivos fora de deps.
Foram verificados os 133 registros do manifesto principal e os 28, 30 e
37 registros dos manifestos de M104R, R2 e R3. Há sobreposição entre
manifestos. A referência externa autentica os bytes em relação aos hashes
recebidos. Não foi fornecida assinatura de autoria.

A execução de m104r4.py sem modificações, em dois processos Python 3.12
com python-flint 0.9.0, 2048 bits, H=104, FAR=8000 e STOP=12000,
regenerou os dois JSON em r4-replay com igualdade byte a byte.
Os verificadores aceitaram ambos nos modos normal e otimizado.

| Setor | Último aprovado pelo programa R4 | SHA-256 regenerado |
|---|---:|---|
| par | 104 | `253838ef2573315216df422ace53a341c905f1880d4daaf985be0f1326b6048e` |
| ímpar | 102 | `afdbbfe27c6a45d564ee970ea7094f83cb0a8222a3819085ba163c1992a28cee` |

Os JSON em r4-replay documentam o comportamento histórico. A igualdade
de arquivos não basta para validar a prova matemática.

## Falha na montagem das duas bandas exteriores

No original, m104r4.py, função build_rest_rows, armazena as linhas de
translation_rows_range em rows_list. A função folded_woodbury_pieces
passa band_rows[idx][2] diretamente a gram_blocks nas linhas 667–668.
Nas duas paridades a configuração adotada incorpora ambas as bandas.
Para [8000,12000), em contraste, build_structure da R3 aplica log_rows.

Denote por P as linhas das translações. Parseval usa P transposta vezes P.
O cruzamento para a inversão precisa, para n=2i+p e grau m da cabeça, de

$$
V_{im}=\\frac{\\sqrt{(2n+1)(2m+1)}}{(n-m)(n+m+1)}-P_{im}.
$$

Passar P no lugar de V altera os blocos D e X do teorema 4 da R4.
Não há controle do sinal da alteração do débito. Portanto os certificados
históricos isoladamente não justificam o piso físico pretendido. Isso
não afeta o caminho independente de matrix.py, que usa a montagem
assinada no bloco próximo e uma cota exterior separada.

## Portabilidade e execução

Forneça o ZIP original e, para comparar o patch, também o arquivo .patch.
A partir desta pasta, com o ambiente Python acima:

```sh
python audit_r4.py "NUMERIA_V186_M104R4.zip" --patch "NUMERIA_V186_M104R4.patch"
python audit_r4.py "NUMERIA_V186_M104R4.zip" --mode regen --output resultados-r4
python audit_r4.py "NUMERIA_V186_M104R4.zip" --mode verify --output resultados-r4
python audit_r4.py "NUMERIA_V186_M104R4.zip" --mode matrix --output resultados-r5
```

Os modos regen e matrix aceitam --parity 0 ou 1. O lançador resolve os
caminhos pelo repositório, verifica M53/M45/M31 e os cinco ZIP de entrada,
extrai a R4 em área temporária e usa o mesmo Python do processo chamador.
O modo regen preserva o motor original. Para verificar e testar, o
lançador remove inserções de caminhos locais em cópias privadas, mantém
as guardas sob -O e usa uma cópia de deps/NUMERIA_V186_M104R para
simular a fonte histórica. Nenhum diretório histórico real é movido.
O patch é aplicado exclusivamente em pasta temporária para comparação.

Em cada modo do Python passaram 20 testes herdados, cinco verificações
numéricas e três novos testes. O pacote rejeitou as 49 mutações da suíte
de dependências e as 24 mutações estruturais. O novo teste injeta
deliberadamente P em lugar de V em ambas as bandas e paridades.
