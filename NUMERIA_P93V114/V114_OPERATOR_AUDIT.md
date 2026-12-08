# V114 — auditoria do operador excepcional em `stable_joint`

## Resultado e alcance

**Gate V114: inconclusivo para a identidade de corte variável pedida; extensão 650+12 bloqueada.** A fonte define um complemento projetado positivo, mas usa um projetor fixo `P600 + U600 U600*`, não uma família `Pi_m` que varia com `m`. O objeto codificado é um Gram/compressão por uma aplicação de síntese; a fonte não constrói um único operador excepcional autoadjunto `D_exc` e as projeções enriquecidas `Pi_600`, `Pi_800` necessárias para a identidade postulada. Não alterei a fonte histórica nem os certificados.

Auditoria estática feita sobre o commit V97 `f0be347e9bf33ce37e1e094308253d61df189557`, com a fonte `NUMERIA_P93V93B/joint.py` SHA-256 `b93d71c2bcc7a455679143c25da3816107fd59d64e8785b0485ce8221a1cb337`, e os arquivos V89/V93A enumerados no manifesto SHA-256. As conclusões abaixo são da implementação efetiva, não de exemplos sintéticos.

## Espaço, kernel e projeções que a fonte realmente usa

Para cada paridade `p`, o kernel de `NUMERIA_P93V88/gram.py::sample_kernel` é

\[
K_p(t,u)=\frac{\sin(a(t-u))}{\pi(t-u)}+(-1)^p\frac{\sin(a(t+u))}{\pi(t+u)}.
\]

Ele é o Gram de funções reais limitadas: em `L²([0,a],2 dx/π)`, tome `k_{t,0}(x)=cos(tx)` e `k_{t,1}(x)=sin(tx)`. Portanto \(K_p(t,u)=\langle k_{t,p},k_{u,p}\rangle\), e \(\|k_{t,p}\|²\le 2a/π\). A matriz `legs[p]` fornece os coeficientes Fourier–Legendre dos `k_t`; `legs legs*` é o kernel da projeção ortogonal `P600` (600 modos por paridade).

O restante do kernel é

\[
S=K-\mathrm{legs}\,\mathrm{legs}^*=\operatorname{Gram}(Q_{600}k_t),
\qquad Q_{600}=I-P_{600}.
\]

Com os 12 funcionais de momento (a matriz `W` e os mesmos pesos racionais da fonte), a Gram residual é `G=W S W*`. A V88/V89 arquiva os recintos positivos de `G`; se \(G=LL^*\), a base exata normalizada é formada pelos 12 vetores

\[
u_j=\sum_i (L^{-1})_{ji}Q_{600}g_i.
\]

Logo \(U_{600}U_{600}^*\) é um projetor ortogonal contido em `Q600`, e

\[
Q_{loc}=I-P_{600}-U_{600}U_{600}^*
\]

é um projetor ortogonal fixo, autoadjunto, de norma no máximo 1. Os recintos de interpolação e a aproximação `U0` são tratados separadamente pelas cotas V93A `stable_bounds`; a fórmula ideal abaixo é antes desses erros.

## Identidade exata que explica `completion`

Em `stable_joint` (linhas 121–131), `S=K-legs legs*`, `U0=L^{-1}WS`, `V_m=[P_m;U0]`, `WD=V_m diag(weights)` e `action=WD U0*`. Assim,

\[
\texttt{completion}=WD\,S\,WD^*-(WD\,U_0^*)(WD\,U_0^*)^*
                 =WD(S-U_0^*U_0)WD^*.
\]

No limite de fonte e base exatas (`U0=U600`), isso é a compressão

\[
\texttt{completion}=F_m^*Q_{loc}F_m\succeq0,
\]

para a aplicação de síntese `F_m` definida pelos blocos `WD`. Isso demonstra a autoadjunção/positividade da forma finita e a limitabilidade do operador de síntese (posto finito; os vetores `k_t` têm norma uniformemente limitada e a densidade tem massa finita). A fonte não define, porém, `D_exc` como um operador autoadjunto quadrado no mesmo espaço sobre o qual `I-Pi_m` atua. A forma mais fiel ao código é `F_m* Qloc F_m`, não `D_exc(I-Pi_m)D_exc`.

### O que a implementação não prova

1. `Qloc` usa `P600` e `U600` em todos os cortes; `m` altera as linhas de teste de `V_m`, não o projetor residual. `run()` inclusive fixa `m=M=24`; a lista exportada é somente `(4,8,12,16,20,24)`.
2. A fonte não constrói `U800` nem `Pi_800`. `U600` vive em `Q600` e pode ter componentes nos modos 601–800; portanto não se demonstrou `P600+U600U600* ⊂ P800+U800U800*`.
3. `legs` tem 600 colunas por paridade. O caminho atual não aceita `m=650`: além do preflight `m==24`, o bloco de projeção não contém colunas 601–650. A fonte de integração refinada, após `configure()`, usa 64 nós racionais por bloco, não 128. Não existe no pacote examinado um artefato alternativo de 128 nós que permita afirmar preservação dessa configuração.
4. Portanto não há uma aplicação única, independente de `m`, nem inclusões ortogonais certificadas dos espaços enriquecidos 600/800 às quais aplicar uma comparação Loewner real. A construção 650+12 não foi iniciada.

## Sinal correto e desigualdade reparada

A identidade abstrata tem sinal **positivo**. Para um operador autoadjunto limitado `D` e projetores ortogonais aninhados `Pi_600 <= Pi_800`, com `η=1/16` mantido fixo,

\[
R_m=\eta^{-1}D(I-\Pi_m)D,
\quad
R_{600}-R_{800}=\eta^{-1}D(\Pi_{800}-\Pi_{600})D
=\eta^{-1}[(\Pi_{800}-\Pi_{600})D]^*[(\Pi_{800}-\Pi_{600})D]\succeq0.
\]

A versão que corresponde diretamente ao Gram do código, para uma mesma aplicação limitada `F` (não necessariamente autoadjunta), é

\[
R_m=\eta^{-1}F^*(I-\Pi_m)F,
\quad R_{600}-R_{800}=\eta^{-1}F^*(\Pi_{800}-\Pi_{600})F\succeq0.
\]

Esta conclusão exige o **mesmo `F`**, as mesmas métricas e projetores realmente aninhados. O `completion` atual usa `F_m` e `Qloc` fixo; não é evidência de que a comparação 600/800 acima se aplica. A operação `- action action*` em `completion` tem o sinal correto: remove a projeção `U600` de `Q600`. Trocá-la para `+` quebraria a projeção residual. Não foi encontrada inconsistência de sinal algébrica nessa linha; o problema auditado é a identificação de `Qloc` com uma família `I-Pi_m` que a fonte não implementa.

## Métrica, eta e erros

`ETA` vem de `NUMERIA_P93V87/moment_budget.py` e vale exatamente `1/16`; `stable_joint` aplica `1/ETA` apenas ao `completion`. A norma combinada arquivada é um limitante, não uma definição de `D_exc`. Os erros de interpolação do kernel e da direção alimentam `stable_bounds(d,delta,e)`; `stable_joint` devolve a forma central e um escalar `err` separado, e `run()` inclui esse `err` uma única vez no débito escalar `loss`. Não há motivo para reaplicar `eta` nem para duplicar o erro ao reutilizar a cabeça V108. O limite histórico GL ordinário permanece no `H` autenticado da V97; V113 transforma blocos, não refaz esse débito.

O débito exterior não decorre automaticamente da monotonicidade de `Qloc`: a fonte V89 explicita que qualquer troca de `eta` exige recarregar o orçamento exterior. Esta auditoria mantém `eta=1/16` e não recalcula o orçamento.

## V113 e extensão incremental

`v113.py` carrega e autentica o SHA do fator V112 já certificado, reutiliza `R`, e fornece `C=R*B`. O produto necessário é aplicado como

\[
TY=R^*(H(RY)),
\]

sem formar de novo `T=R*HR`. Com `E=C-TY` e o piso arquivado `T>=gamma I`, usamos o dyádico fixo `delta=gamma/2` e certificamos

\[
S_{res}=D-C^*Y-Y^*C+Y^*TY-E^*E/\delta.
\]

Como `E^*T^{-1}E <= E^*E/delta`, `S_res` é minorante do complemento de Schur exato. A rotina certifica apenas se o recinto Arb da matriz residual tem piso estritamente positivo pelo gate de dominância; caso contrário informa inconclusivo. Qualquer mudança de `H` invalida o piso herdado e requer prova nova.

A autenticação real do fator V112 confirma SHA-256 `b41e9bb...10ed`, as duas paridades, dimensão 612, 768 bits, a ligação aos hashes V97 e ausência de quadratura ou débito GL repetidos. O piso original é preservado; o código usa metade dele como `delta` para margem conservadora. O replay do precondicionador existente já verificou `R*HR` em Arb para ambas as paridades.

**Não há no material acessível** o bloco cruzado Arb `B` para os 50 novos modos nem o bloco `D` 50×50, com métrica, erros e orçamentos ligados aos mesmos hashes. Tampouco existe um `Y` fixo derivado dos dados reais. Por isso a rotina V113 não tem entradas para executar um gate real em 650+12. Os quatro testes Arb cobrem a desigualdade residual e os estados inconclusivos, mas não são apresentados como certificado da extensão.

## Estado final

- **Certificado reutilizado:** cabeça V108 600+12, dois fatores 612×612, pisos positivos, 768 bits, uma contabilização GL.
- **Auditoria V114:** o residual implementado é `F_m* Qloc F_m` para `Qloc=I-P600-U600U600*`; não se provou que ele seja o residual de uma família `Pi_m` 600/800.
- **Implementação V113:** gate Arb e produtos associados implementados; sem blocos reais não há Schur incremental a certificar.
- **Bloqueado:** 650+12, progressão 700/750/800, e qualquer cruzamento 23/RH global. Nenhuma quadratura, largura matemática ou certificado histórico foi alterado.
