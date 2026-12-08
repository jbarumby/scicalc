# P93–V115: medida e operador excepcional comum

A medida excepcional pode ser reconstruída exatamente a partir da tabela V86 autenticada. Ela define um operador integral comum, positivo e de traço finito em cada paridade. Os pesos nodais de 64 pontos reproduzem exatamente os primeiros 64 momentos centrados de cada bloco. O transporte algébrico de um subespaço fixo dá projetores aninhados com `η=1/16` inalterado. A identificação desse modelo com o débito completo de `stable_joint`, porém, ainda não foi demonstrada; tampouco há os coeficientes e blocos necessários para emitir o certificado numérico 650+12.

## Medida excepcional recuperada

A tabela V86 autenticada contém células unitárias `[j/16,(j+1)/16]` e inteiros `d_j` em milionésimos. Sobre os três blocos excepcionais `68`, `175` e `424`, a medida é

\[
 d\nu(t)=\rho(t)\,dt,\qquad \rho(t)=d_j/10^6
\]

em cada subcélula refinada. Fora desses suportes, `ρ=0`. O hash da tabela é `01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d`.

Os suportes exatos são `[42129/8,21069/4]`, `[53805/8,26907/4]` e `[170839/16,21357/2]`. Os blocos 175 e 424 usam 64 subcélulas por célula original, com passo `1/1024`. O bloco 68 usa 256 subcélulas por célula, com passo `1/4096`. Sua densidade fina é o mínimo entre a majorante refinada e a densidade original correspondente. Isso prova a dominação ponto a ponto usada para reduzir a massa.

O replay racional em `measure-replay.json` registra as massas exatas. Para os três blocos, respectivamente, elas são `17022585117/4096000000`, `405188771/102400000` e `3913824041/1024000000`. A massa total é `48885432121/4096000000`. O replay liga a tabela ao mesmo contexto de largura e à configuração refinada de `stable_joint`, sem recalcular quadraturas nem refatorar matrizes. [1] [2] [3]

## Operador de Hilbert comum

Para cada paridade, use o espaço \(\mathcal H=L^2([0,a],2dx/\pi)\). Defina `k_{t,0}(x)=cos(tx)` e `k_{t,1}(x)=sin(tx)`. Então o kernel de `gram.sample_kernel` satisfaz

\[
K_p(t,u)=\langle k_{t,p},k_{u,p}\rangle_{\mathcal H}.
\]

O operador excepcional comum que a medida determina é

\[
D_{\nu,p}=\int |k_{t,p}\rangle\langle k_{t,p}|\,d\nu(t).
\]

Ele é positivo e autoadjunto. Como `||k_{t,p}||²≤2a/π` e `ν` é finita, é de traço finito, com `tr(D_{ν,p})≤(2a/π)ν(ℝ)`. A forma projetada no complemento de Legendre é `Q600 Dν,p Q600`, onde `Q600=I−P600`. A forma local enriquecida usa ainda o complemento do subespaço de momentos `U600`.

Esse operador é comum e não depende da malha nodal nem do corte `m`. Ele fornece uma reconstrução exata a partir da medida. Ainda falta provar que o débito completo montado por `stable_joint` é precisamente `η⁻¹Dν(I−Π_m)Dν`. A rotina atual monta separadamente `direct=WD V*` e `completion=WD(S−U0*U0)WD*`; em limite ideal, a segunda parcela é uma compressão por `Qloc=I−P600−U600U600*`. Além disso, `F_m` muda com as linhas de teste. A matriz codificada, portanto, não é por si só a identidade do operador comum postulada em V114. [4] [5]

## Pesos nodais e passagem ao operador exato

`stable_joint` configura 64 nós racionais por bloco. Para cada bloco, os pesos racionais `w_i` satisfazem exatamente

\[
\sum_{i=1}^{64}w_i(t_i-c)^k=\int (t-c)^k\,d\nu(t),\qquad 0\le k<64,
\]

com `c` igual ao centro do bloco. O replay V115 recalcula os momentos como somas racionais sobre as células finas e verifica as 64 igualdades em cada bloco. A função usa a linha de pesos de momento zero do source refinado. Esses pesos não são assumidos positivos. A garantia vem da exatidão polinomial e do resto de interpolação vetorial, não de tratar a regra como uma medida nodal positiva. [2] [3] [4]

Para um bloco de comprimento `ℓ`, massa `M` e ordem `N=64`, o limite de produto arquivado é

\[
\epsilon_{prod}=\frac{2aM}{\pi_{LO}}\frac{(2a\ell)^{64}}{64!},
\qquad 0<\pi_{LO}<\pi.
\]

Ele decorre de interpolar o kernel de produto em cada bloco e limitar a derivada de ordem 64 pela representação de Gram. `π_LO` é o limite racional inferior usado no certificado, para arredondar a cota para cima. A cota de erro do vetor interpolado é propagada separadamente para a direção `U0`. `stable_bounds` converte o erro do átomo e o erro de direção em `ed` e `ec`. O código acrescenta `ed+η⁻¹ec` uma vez ao débito escalar. O fator permanece exatamente `η=1/16`; nenhuma reserva exterior é recalculada nem cobrada uma segunda vez. [1] [5] [6] [8]

O argumento nodal-exato dá recintos para as formas e para o operador integral. Ele não prova, sozinho, que os pesos nodais formem um operador positivo nem que o corte do projetor varie de modo aninhado. Essas duas questões têm gates separados.

## Transporte dos projetores com `η` fixo

Fixe o mesmo espaço de direções excepcionais `U` em todos os cortes. Escreva `P_m` para a projeção sobre os primeiros `m` modos e `Q_m=I−P_m`. Defina

\[
\mathcal S_m=P_m\mathcal H+\operatorname{Ran}(U),\qquad
\Pi_m=P_m+Q_mU(U^*Q_mU)^{-1}U^*Q_m,
\]

sempre que a Gram `U*Q_mU` tenha piso estritamente positivo. A fórmula é o projetor ortogonal sobre `S_m`. Como `P_m H⊆P_n H` para `m≤n` e o mesmo `Ran(U)` é mantido, `S_m⊆S_n`. Logo `Π_m≤Π_n`.

Com o mesmo operador autoadjunto `Dν` e o mesmo `η=1/16`, segue

\[
R_m=16D_\nu(I-\Pi_m)D_\nu,\qquad
R_{600}-R_{650}=16D_\nu(\Pi_{650}-\Pi_{600})D_\nu\succeq0.
\]

A diferença é positiva porque `Π650−Π600` também é um projetor ortogonal. O módulo `projector_transport.py` implementa a fórmula em coordenadas finitas e calcula o termo de diferença com Arb. Ele se recusa a prosseguir se a Gram residual não tiver piso positivo ou se `η` diferir de `1/16`. Os testes usam matrizes sintéticas; eles validam a álgebra, não certificam as coordenadas V97.

Para certificar a instância NUMERIA, ainda é preciso fornecer os 12 vetores de `U600` nas coordenadas `601–650`, um limite rigoroso para a cauda acima do espaço representado e um piso Arb positivo para `U600*Q650U600`. O arquivo atual não contém esses recintos. O argumento de inclusão de subespaços dá o sentido correto da comparação; a matriz transportada ainda não foi certificada numericamente.

## Integração com V112/V113 e estado de 650+12

O fator V112 reutilizado por V113 atua sobre a cabeça antiga de dimensão 612 por paridade. O V113 forma `C=R*B` e `TY=R*(H*(RY))`, depois testa o minorante residual com `Y` diádico fixo e `δ=γ/2`. Essa etapa só pode começar quando os acoplamentos novos `B`, o bloco diagonal `D` e uma proposta `Y` real estiverem certificados para a mesma métrica, os mesmos erros e a mesma contabilização GL. O replay atual não contém esses três objetos para os 50 modos adicionais. [7]

O caminho V97 também fixa `m=24` e seu preflight rejeita outros cortes. O bloco `legs` disponível tem 600 colunas. A fonte não exporta os vetores enriquecidos transportados para `P650+U600`, nem o orçamento exterior atualizado para a métrica transportada. Assim, V115 prepara e testa a estrutura do certificado, mas não emite uma certificação 650+12. Não houve quadratura nova, fatoração completa nem alteração dos arquivos ou certificados históricos. Não se declara cruzamento 23 nem RH global.

## Referências

[1]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V89/exceptional.py "Construção da medida, pesos e complemento excepcional V89"
[2]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V88/gram.py "Kernel de Gram, momentos racionais e interpolação nodal V88"
[3]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V91/upgrade.py "Configuração refinada de 64 nós e 768 bits"
[4]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V93B/joint.py "Montagem stable_joint e gate de dimensão 24"
[5]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V93A/stable.py "Propagação rigorosa dos erros de interpolação e direção"
[6]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V87/moment_budget.py "Orçamento excepcional e eta fixo igual a um dezesseis avos"
[7]: https://github.com/jbarumby/scicalc/pull/123 "Infraestrutura V112/V113 e auditoria V114"
[8]: https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V87/phase.py "Limite racional inferior de pi usado nas cotas"
