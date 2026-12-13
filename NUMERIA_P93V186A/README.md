# NUMERIA P93–V186-A — retomada local

Base Codex: 502bb024c57c2309f713cae8c27b6b61087fe137. A CI piloto 49024113301 aprovou os quatro jobs; relatórios do Codex registram 53 testes por modo, não repetidos nesta rodada.

## Evidências novas

Os artefatos dos painéis 139–143 e 145 foram autenticados e cotejados localmente com o fator R original (b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed). Em 864 nós: 367200 entradas C sobrepostas, 164860 contidas; 30000 D contidas, zero disjunções. Painel 145 usa o novo runner de momentos V186. Cotejos acumulados incluindo os resultados herdados: 35/248 painéis, 5040 nós, 2317000 recintos. Painel 144 tem checkpoint reportado pelo Codex, mas seus bytes ainda não foram recuperados localmente.

V176–V172: 75 grupos originais reproduzidos, 9930000 extremos, 301 entradas de manifestos, igualdade exata dos incrementos e acumulados. V176 normal e -O idênticos; V175–V172 em -O. Total herdado + atual: 225/711 grupos. Replay histórico não é reavaliação dos integrandos.

## Aplicação do Schur anisotrópico do PROOF.md V186

Usando o R original em malha 2^-800, C da V182 em 2^-768, produtos GMP assinados, Gram intervalar dirigido e congruência diádica, obtivemos:

| Paridade | theta | piso físico condicional | piso Schur |
|---|---:|---:|---:|
| par | 9933/10000 | 7.713720751180449e-113 | 0.007010193835829086 |
| ímpar | 1987/2000 | 2.3600565449845578e-108 | 0.006102728433934662 |

Os testemunhos foram reproduzidos sem NumPy em Python -O. A busca em theta é heurística e falhas são inconclusivas. A prova é condicionada à cabeça, aos recintos da montagem histórica e aos débitos analíticos aplicáveis. Não há certificação global.

Pacote local NUMERIA_P93V186A_RETOMADA_ANISOTROPICA.zip, SHA256 de249662cbb8899cf3ce3581359472c22793aae2bcb61645191684b555afa854, 42 entradas de manifesto verificadas. Contém scripts, testemunhos exatos, logs e resultados; os originais volumosos ficam locais. Os seis cotejos em Python -O passaram, consolidação normal/-O idêntica. Um lote local atingiu timeout após emitir os resultados, seus dez JSONs de paridade foram verificados na consolidação.

## Próxima execução

Run 49026107432: quatro lotes de cinco painéis (146–166 exceto 150). Plan/prepare aprovados e replay em andamento na última consulta. Política e SHA256SUMS atualizados, sem alteração do runner matemático. Os volumes necessários foram recuperados e auditados localmente. Permanecem falsos head650_release, crossing_certified, RH_certified e os flags de fechamento integral. Main intacta.
