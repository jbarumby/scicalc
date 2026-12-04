# NUMERIA–RIEMANN P93-V.85

A V85 audita o fechamento iniciado na V84, certifica um minorante mais forte na largura de 19 e verifica os orçamentos analíticos condicionais de uma janela imediatamente acima de 23. Os cálculos da V85 são independentes da execução matricial em curso. [V84 no GitHub Actions](https://github.com/jbarumby/scicalc/actions/runs/47246461442)

| Área | Resultado |
| --- | --- |
| Fechamento de 19 | Código da cadeia V81–V84 auditado. Os pisos de 600, 800 e 1.000 modos, em ambas as paridades, foram conferidos no artefato oficial da V82. |
| Localização na largura de 19 | O esquema conjunto usa $c=1{,}772573$ e reduz os fatores de Young de dois blocos. Com os fatores antigos, outra cota certificada é $c=1{,}770735$. |
| Compressão aos modos acima de 600 | Um testemunho dirigido certifica norma superior a $1{,}74$ para o multiplicador complementar usado na V81 em ambas as paridades. |
| Schur na largura de 19 | A banda dominante $[4250,4500]$ usa $\lvert s_{11}\rvert<12$. Sua concentração fica abaixo de $5{,}217\times10^{-50}$ no setor par e $2{,}922\times10^{-50}$ no ímpar. A combinação com a nova localização dá piso da cauda superior a $0{,}227426999999$ e uma cabeça suficiente maior em ordem de Loewner. |
| Pré-teste de 23 | Doze termos regulares, absorção de Binet em $\Omega=150\,000\,000$ e fim suficiente para a tabela em $21\,000\,000$. No corte de 3.675 modos por paridade, GL120 tem erro em norma inferior a $2{,}816\times10^{-96}$. Schur fecha sob a hipótese de um teto de localização $c\le1{,}96$. |
| Obstrução para 23 | Um testemunho do déficit comprimido acima de 600 modos dá norma superior a $1{,}95$ nos dois setores. Com fatores de Young até 32 no suporte do testemunho, a norma complementar supera 2 e esgota a reserva escalar. |
| Correção local para 23 | Uma direção adicional por paridade reduz a cota da norma residual do bloco testemunha para menos de $0{,}112219$. A comparação abrange apenas esse bloco do déficit. |
| Adendo V77 | O teste C2 corrigido passa com folga dirigida superior a $3{,}471354184\times10^{-8}$. A prova do piso registra onde o débito direcional é pago. |

O esquema conjunto de 19 melhora simultaneamente a cabeça suficiente e a reserva exterior da V81. As duas alternativas V85 de localização têm débitos de cabeça diferentes. O valor de $c$ sozinho é insuficiente para ordenar as duas cabeças em ordem de Loewner.

## Evidências e hipóteses pendentes

- [Auditoria da cadeia](CLOSURE_AUDIT.md) e [registro de proveniência](closure-audit.json) detalham os recintos herdados, Schur deslocado, validação do checkpoint e verificador final. O [ZIP oficial compacto da V82](evidence/v82-source-evidence.zip) foi autenticado integralmente. O arquivo binário de 78 MB da V82 tem SHA oficial fixado na V84 e a execução da V84 concluiu sua etapa de autenticação.
- [Localização](LOCALIZATION.md), [concentração por Bessel](BESSEL.md) e [orçamento conjunto de Schur](SCHUR.md) contêm as demonstrações. Os respectivos JSONs têm números racionais ou diádicos. Os hashes das fontes de fechamento são verificados separadamente pelo código de auditoria.
- [Pré-teste de 23](PRIME23.md) distingue as cotas dirigidas da busca exploratória em `float64`. A busca assinalou 37.043 células candidatas. O replay dirigido da tabela, a cota superior de localização e as matrizes completas permanecem pendentes.
- [Adendo V77](V77_ADDENDUM.md) preserva o ZIP recebido, o replay corrigido e a análise do piso. Foram reproduzidas as 63 verificações com um pacote reconstruído a partir das fontes públicas. A Gram direcional completa e a verificação direta de dois ZIPs históricos citados no adendo permanecem pendentes.

O cruzamento de 19 depende do verificador final da V84. A próxima prioridade matemática independente é certificar a tabela de 23 e testar uma localização que inclua a direção testemunha no espaço finito. Será preciso refazer os débitos da cabeça e as cotas entre blocos para obter uma reserva exterior positiva. A Hipótese de Riemann global continua em aberto.

## Reprodução

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1
sha256sum -c NUMERIA_P93V85/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V85 -t . -v
python -O -m unittest discover -s NUMERIA_P93V85 -t . -v
python -O -m NUMERIA_P93V85.closure_audit
python -O -m NUMERIA_P93V85.bessel_tail --verify NUMERIA_P93V85/bessel_tail.json
python -O -m NUMERIA_P93V85.localization --verify NUMERIA_P93V85/localization.json
python -O -m NUMERIA_P93V85.schur --verify NUMERIA_P93V85/schur.json
python -O -m NUMERIA_P93V85.prime23 --verify NUMERIA_P93V85/prime23.json
python -O -m NUMERIA_P93V85.v77_addendum --verify NUMERIA_P93V85/evidence/v77_addendum.json
```
