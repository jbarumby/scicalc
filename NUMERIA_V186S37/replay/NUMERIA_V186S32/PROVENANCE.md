# Fontes e dependências de V186-S32

| Fonte | Identificador | Uso |
| --- | --- | --- |
| S31 | b2c1211ac9ffba60d182ff51ef3434d740addf87 | Cronologia, fórmula de Binet, normalização, rotina de concentração. |
| Preparação V97 | artefato 16950380037 | Largura em nodes.json e refined-gram.json. SHA-256 do ZIP, dos nós e do Gram fixados em S31. |
| V86 | execução 47254487544, artefato 15803842866 | Tabela de déficit sobre as doze potências primas até 19. |
| V186-M | execução 49146254803, artefato 16690210478 | Localização, recintos locais, pesos inteiros e linhas de Schur de referência. |
| V186-M | execução 49146254803, artefato 16690190023 | Vinculação da definição do excepcional, da largura e da reserva 1/16. |
| V186-M | execução 49146254803, artefato 16690226620 | Certificação da tabela espectral em toda a banda. |
| Código histórico | f0be347e9bf33ce37e1e094308253d61df189557 | Extrato sem alteração para o replay ordinário. |
| S30 | extrato do histórico herdado da S31 | Teste de consistência entre os recibos do Schur250, testemunhas e matrizes K400. |

A reprodução local confere SHA-256 dos quatro ZIPs do cap, os três
manifestos internos da V186-M, os dois arquivos da tabela V86 em
cada artefato, as 37.043 células positivas listadas e a decomposição
em 5.157 grupos. O certificado remoto registra 13.880.957 folhas
omitidas e 3.381.742 subdivisões. Os arquivos históricos não foram
alterados. O manifesto do pacote verifica adicionalmente o extrato
de código carregado pelo replay local. Os hashes não substituem a
verificação das desigualdades. [Execução V186-M](https://github.com/jbarumby/scicalc/actions/runs/49146254803) · [V86](https://github.com/jbarumby/scicalc/actions/runs/47254487544)

A busca pelos originais S27B e S28 conferiu as referências Git
remotas por nome e os registros acessíveis da cadeia S30/S31.
Isso deixou os dois originais sem autenticação. A cópia local da
S30 contém seus próprios recibos condicionais, suficientes para
o controle de coerência de hashes incluído na suíte. A identidade
histórica L2 continua a exigir a vinculação, entrada a entrada ou
por um erro de operador dirigido, dos acumulados da cabeça V97 e
blocos discretos ao minorante físico, incluindo as omissões e os
coeficientes beta.
