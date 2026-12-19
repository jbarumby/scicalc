# Auditoria de proveniência S37–S40

A referência autenticada da S37 é o commit
`9f58bce9190bdbe0f682d05a3b10869fec6ee186` do PR #128. Para a S38,
é `9fcfac7c97aa2b659f165d6b7949a30505eac5ca` do PR #129.
O verificador compara os ZIPs locais aos bytes retornados pela API
para cada commit e confere SHA-256 do arquivo, cobertura do manifesto
e SHA-256 de cada membro. Também verifica a relação direta de
parentesco entre a S38 e a S37. O relatório identifica as versões e
os hashes exatos. [PR S37](https://github.com/jbarumby/scicalc/pull/128) · [PR S38](https://github.com/jbarumby/scicalc/pull/129) · [Relatório](DEPENDENCIES.json)

A busca pelos originais da V186S39 e V186S40 ANGULAR examinou as
referências remotas disponíveis, os títulos e nomes de branches
dos PRs, a busca de commits do repositório e a listagem de releases
e artefatos de Actions. Também examinou 1.284 nomes de membros em
55 ZIPs acessíveis nas pastas de anexos e de downloads, além de
nomes de arquivos do ambiente. Nenhum desses caminhos forneceu
um commit, ZIP, manifesto ou certificado identificado como
V186S39 ou V186S40 ANGULAR. Os arquivos da etapa distinta P93–V39
ficam fora desse escopo. A comparação histórica com os dez modos
da S39 e com os limites específicos da seção 2 da S40 exige os
originais ou referências autenticáveis. Os resultados S41 em dez
modos, quando produzidos, são reconstruções físicas independentes
a partir dos dados da S37 e da S38.

O verificador pode repetir as duas versões originais em um
diretório temporário com espaço suficiente. Use a pasta que
contém os dois ZIPs e instale a versão python-flint 0.9.0.
As opções adicionais aceitam os arquivos históricos S30/S27C
usados nos respectivos verificadores. O log registra os resultados
efetivamente executados, inclusive os modos normal e otimizado.
[Script](audit_dependencies.py) · [Log](dependencies-replay.log)

    python audit_dependencies.py --archives /caminho/downloads --github
    python audit_dependencies.py --archives /caminho/downloads --github --replay-dir /caminho/scratch

Os testes de S37 e S38 não identificam a matriz histórica K400 com
a compressão física. A ponte S30 e os indicadores L2, L3 e RH
continuam tal como registrados nos certificados anteriores.
