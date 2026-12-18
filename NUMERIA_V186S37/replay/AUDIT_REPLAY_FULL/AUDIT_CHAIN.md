# Auditoria da cadeia do cap espectral até L2 e L3

## 1. O operador efetivamente limitado

Fixe a largura racional autenticada da V85 e uma paridade \(p=0,1\) em
\(H_p=L^2([-a,a])_p\). Defina
\(k_{0,t}(x)=\cos(tx)/\sqrt{\pi}\),
\(k_{1,t}(x)=\sin(tx)/\sqrt{\pi}\) e \(K_pf(t)=\langle k_{p,t},f\rangle\).
Com o fator \(1/\sqrt{\pi}\) em frequência positiva, \(K_p\) é uma
isometria. O núcleo exato das avaliações é
\[
\langle k_{p,t},k_{p,u}\rangle =
\frac{\sin(a(t-u))}{\pi(t-u)}+
(-1)^p\frac{\sin(a(t+u))}{\pi(t+u)}.
\]
Os quocientes em zero são interpretados pelo limite \(a/\pi\).
O núcleo misto seno–cosseno é identicamente zero pela simetria do
intervalo. A identidade resulta das fórmulas do produto de seno ou
cosseno e fixa o sinal do termo refletido.

Para as doze potências primas até 19, escreva
\[
s(t)=\Re\psi(1/4+it/2)-\log\pi-2
-\sum_{q=r^k\le19}\frac{2\log r}{\sqrt q}\cos(t\log q),
\qquad d_*(t)=(-s(t))_+.
\]
Em \([4500,\,21000000]\), a tabela V86 fornece uma majorante por
degraus \(d\ge d_*\), com a cobertura integral registrada na execução
V186-M. Nas três regiões excepcionais usa-se uma majorante refinada
\(d_X\) tal que \(d_*\le d_X\le d\). Para cada grupo ordinário \(I_i\)
e para a união excepcional \(X\),
\[
D_i=K_p^*\mathbf 1_{I_i}dK_p,\qquad D_X=K_p^*\mathbf 1_Xd_XK_p.
\]
A tabela cobre o déficit do símbolo deslocado \(s\) nessa faixa. O
primo 23 entra pela borda na rota histórica, e a eventual ausência de
déficit acima da tabela vem da estimativa separada de Binet da V85.

Seja \(P=P_{\mathrm{loc},p}\) a projeção ortogonal na soma dos primeiros
600 modos Legendre e das quatro direções
\[
w_{p,b,j}=\int_{I_b}d_X(t)(t-b)^jk_{p,t}\,dt,\qquad j=0,1,2,3
\]
em cada um dos três grupos excepcionais de centro \(b\). Escreva
\(Q=I-P\), \(\eta_X=1/16\), e seja \(k_i>1\) o respectivo fator de
Young autenticado para cada grupo ordinário. O objeto do cap é
\[
Q\bigg[\sum_i \frac{k_i}{k_i-1}D_i+D_X\bigg]Q+\eta_X Q
\preceq c_pQ,\qquad
c_0<1{,}953572905,\qquad c_1<1{,}953517691.
\]
Ambas as desigualdades fecham estritamente abaixo de \(49/25\).
A decomposição usada para devolver o cap ao espaço físico é
\[
\begin{aligned}
D_i &\preceq k_i P D_i P+\frac{k_i}{k_i-1} QD_iQ,\\
D_X &\preceq P(D_X+\eta_X^{-1}D_XQD_X)P+QD_XQ+\eta_XQ.
\end{aligned}
\]
A primeira linha aplica Young a
\(D_i^{1/2}Pf\) e \(D_i^{1/2}Qf\).
A segunda aplica
\(2|\langle QD_XPf,Qf\rangle|\le
\eta_X^{-1}\|QD_XPf\|^2+\eta_X\|Qf\|^2\) ao cruzado da forma.
Logo \(c_p\) é utilizável como débito escalar em \(Q\) desde que os
termos de \(P\) permaneçam na montagem do mesmo minorante.

Na parte ordinária, verificam-se cotas locais por traço ou LDL
dirigido de uma diferença deslocada e as linhas de Schur ponderadas
com aritmética inteira. Na parte excepcional, a ortogonalidade
de \(K_pf\) aos polinômios de grau até três em
\(L^2(I_b,d_X(t)\,dt)\), para \(f\in QH_p\), limita a energia pelo
resto de Taylor de \(K_pf(t)\) em \(b\). O oitavo momento fornece
\[
\|QD_XQ\|\le \frac{2a^9}{9\pi(4!)^2}
\sum_b\int_{I_b}(t-b)^8d_X(t)\,dt .
\]
De fato, a derivada de ordem quatro do núcleo de avaliação tem
módulo no máximo \(|x|^4/\sqrt{\pi}\). Cauchy–Schwarz e
\(\int_{-a}^a x^8 dx=2a^9/9\) dão a constante. O polinômio de Taylor
pode ser subtraído graças à ortogonalidade nesse espaço ponderado.
O replay local verifica 10.308 linhas ordinárias e 3.392 células
refinadas. Autentica por SHA-256 o replay externo das 13.880.957
folhas omitidas da cobertura espectral V86. A enumeração dessas
folhas depende desse artefato.

O espaço \(QH_p\) tem codimensão no máximo 612 e dimensão infinita.
O certificado vale para todo vetor desse espaço e, por restrição,
para o complemento da cabeça \(\operatorname{span}(E_{1050},w_{p,b,j})\),
onde \(E_{1050}\) contém os 1.050 modos Legendre por paridade.
O piso de norma no espaço inteiro seria outra afirmação.
Na banda-testemunha de centro \(84267/16\), a integração Arb
produz quocientes de Rayleigh de \(K_p^*d_* K_p\) estritamente
maiores que \(1{,}98291\) e \(1{,}98269\). Isso refuta o cap para
o déficit sem projeção em cada paridade. O teste incide sobre o
déficit positivo auxiliar. A forma de Weil inclui outras parcelas.

Há uma distinção geométrica adicional para o corte puramente
Legendre. Cada momento de grau zero de um bloco excepcional é uma
função inteira de \(x\) que tende a zero ao longo da reta, por
Riemann–Lebesgue para a densidade integrável de suporte compacto.
O bloco tem massa positiva. No par, \(w_{0,b,0}(0)>0\). No ímpar,
\(w'_{1,b,0}(0)>0\), pois as frequências do bloco são positivas.
Se esse vetor pertencesse a \(E_{1050}\), coincidiria com um
polinômio em \([-a,a]\). Pelo teorema da identidade seria aquele
polinômio no plano complexo. O decaimento na reta então o forçaria
a ser nulo. Assim \(P_{\mathrm{loc},p}H_p\not\subset E_{1050}\), e
\(E_{1050}^{\perp}\not\subset QH_p\) nas duas paridades. A inclusão
inversa também é impossível, uma vez que
\(\dim P_{\mathrm{loc},p}H_p\le612<1050\).
Um novo teste Arb refuta a transferência direta do cap **com a mesma
reserva \(\eta_X\)** ao complemento puramente Legendre
\(Q_N=I-P_{E_{1050}}\). Use \(f=Q_N k_{p,b}/\|Q_N k_{p,b}\|\) com
\(b=84267/16\). A identidade de Fourier–Legendre em cada setor é
\[
K_p e_n(t)=(-1)^{\lfloor n/2\rfloor}\sqrt{2a(2n+1)/\pi}\,j_n(at)
\quad(n\equiv p\pmod2).
\]
Logo a resposta do vetor antes de normalizar é
\[
\langle k_{p,t},k_{p,b}\rangle -
\frac{2a}{\pi}\sum_{\substack{0\le n<2100\\ n\equiv p\pmod2}}
(2n+1) j_n(at)j_n(ab).
\]
A fase cancela no produto. A soma finita é avaliada nos pontos médios
em Arb a 768 bits pela recorrência exata de Bessel iniciada por
\(j_0(x)=\sin(x)/x\) e
\(j_1(x)=(\sin(x)/x-\cos(x))/x\). A variação da soma numa célula de
centro \(m\) é limitada por
\(\sqrt{2a^3/(3\pi)}\,|t-m|\,\|P_{E_{1050}}k_{p,b}\|\), usando
\(\|\partial_t k_{p,t}\|^2\le 2a^3/(3\pi)\) e contração da projeção.
A normalização usa o valor diagonal exato dessa diferença em \(b\).
Em 1.152 subcélulas na banda
\([84258/16,84276/16]\), a monotonicidade da digama e os recintos
Arb dos cossenos dão cotas inferiores da densidade \(d_*\).
Integrar os menores extremos da densidade e da resposta ao quadrado
produz os seguintes minorantes para o quociente.

| Forma no vetor testemunha | Par | Ímpar |
| --- | ---: | ---: |
| Déficit regular \(K_p^*\mathbf 1_{[4500,21000000]}d_*K_p\) | \(>1{,}91893931\) | \(>1{,}91910767\) |
| Mesmo déficit com a reserva \(\eta_X I\) | \(>1{,}98143931\) | \(>1{,}98160767\) |

Como \(\sum_i k_iD_i/(k_i-1)+D_X\) majora o déficit regular,
os dois últimos valores refutam
\[
Q_N\bigg[\sum_i \frac{k_i}{k_i-1}D_i+D_X\bigg]Q_N+\eta_XQ_N
\preceq (49/25)Q_N .
\]
A leitura sem a reserva \(\eta_X\) no complemento puro fica
inconclusiva nesse controle. [Código Arb](test_pure_q.py) ·
[Extremos diádicos](PURE_Q_AUDIT.json)

Uma outra transferência do débito ordinário e excepcional ao
complemento puramente Legendre requer uma estimativa própria. Por
exemplo, se as cargas de cabeça acima tiverem norma no máximo \(M_p\) e
\(r_N=\|P_{\mathrm{loc},p}Q_N\|\), então a mesma soma de majorantes
dá
\[
Q_N\bigg(\sum_iD_i+D_X\bigg)Q_N
\preceq [c_p+(M_p-c_p)_+r_N^2]Q_N .
\]
Essa expressão é um critério suficiente. Nem \(M_p\) nem \(r_N\)
podem ser importados da norma \(c_p\) em \(Q\).

## 2. Cadeia histórica e certificação

| Etapa | Objeto entregue ou premissa | Consequência disponível |
| --- | --- | --- |
| V85 | Largura racional \(a\) com \(\log23<2a<\log25\), símbolo deslocado, doze termos regulares, estimativa arquimediana de Binet, regime \(\Omega=150000000\), \(\eta_e=8/15\), borda 23. A quadratura exploratória tem ordem GL120. | Controle escalar e esquema condicional de Schur com corte histórico próprio, dependente do cap e da cabeça. O resto GL120 vale para a regra e a malha provadas ali. |
| V86/V87, com replay V186-M | Majorante do déficit em \([4500,21000000]\), localização dos grupos ordinários, refinamento das três regiões excepcionais e direções de momentos. | Decomposição em cargas de cabeça e cauda com a mesma largura, projeção e sinal por paridade. A autenticação do replay da tabela e o replay local da localização têm escopos distintos. |
| S27B | Referência a um piso \(4/25\) para um operador positivo \(B_{\mathrm{hist}}\). | Premissa numérica solicitada na S31, com operador original e certificado de origem ainda sem autenticação. |
| S28 | Teste de Birman–Schwinger para canais negativos \(U_{\mathrm{hist}}\) e, quando aplicável, um débito residual \(E\) no mesmo espaço. | A regra abstrata é válida para a decomposição identificada. Os canais originais e sua ligação a \(B_{\mathrm{hist}}\) estão pendentes. |
| S30 | Cabeça histórica com 612 coordenadas, acrescento Legendre de 400, \(N=1000\) e 1012 coordenadas totais por paridade. Schur \(150+250\) de \(K400\) executado com testemunhas dirigidas. | Positividade finita do minorante sob a identificação e as premissas documentadas. Os débitos exteriores reapurados foram construídos para o corte posterior a \(N=3600\). |
| S31 | Vínculo da largura V85 ao preparo, derivadas do símbolo em \([0,4500]\), concentração evanescente de Bessel ponderada por déficits de baixa frequência e teste residual abstrato. | Validação parcial da absorção de baixa frequência. A S31 explicita que as fontes originais S27B/S28 estão pendentes. |
| S32 | Replay projetado de \(49/25\), controles negativos da leitura sem projeção, fórmula física de Weil, débito espacial das translações e diagonal coerciva em \(Q_{1050}\). | O cap entra na rota localizada. A diagonal física tem piso \(0{,}57471\) no par e \(0{,}57493\) no ímpar na contabilidade S32. Um novo \(B,U\) físico suporta um teste residual próprio. |

Para escrever o critério S28 sem ambiguidade de adjuntos, seja \(U\)
um operador que **leva vetores físicos aos canais negativos**.
Suponha \(H\succeq B-E-U^*U\), \(B\succeq bI\), \(E\preceq eI\)
e \(b>e\). Ponha \(B_e=B-eI\).
A condição suficiente é \(\|UB_e^{-1/2}\|<1\), ou, equivalentemente,
\(\|UB_e^{-1}U^*\|<1\).
Para uma proposta \(X\) que vai dos canais ao domínio de \(B_e\) e
\(Z=U^*-B_eX\), a identidade útil é
\[
UB_e^{-1}U^*\preceq UX+X^*U^*-X^*B_eX+(b-e)^{-1}Z^*Z.
\]
O limite vale quando todos os termos representam o mesmo \(B_e,U\).
A S32 usa uma decomposição autônoma
\(W=B_{\mathrm{S32}}-U_{\mathrm{S32}}^*U_{\mathrm{S32}}\).
Em \(B_{\mathrm{S32}}\), o multiplicador arquimediano é
\(\max(\alpha,5)\), as treze translações incluem o 23 e no par
permanece o polo positivo. \(U_{\mathrm{S32}}\) contém o déficit
\(\sqrt{(5-\alpha)_+}K_p\) e, no ímpar, a linha do polo negativo.
Esse \(B_{\mathrm{S32}}\) tem piso superior a \(0{,}23681>4/25\).
As cotas pequenas que a S32 registra para
\(\|U_{\mathrm{S32}}Q_{1050}\|/\sqrt{0{,}23681}\) valem para esses
canais. A relação com o operador original S27B ou S28 permanece
pendente. O teste inverso na parte de cabeça continua em aberto.

## 3. O que falta para usar o cap em L2 e L3

Na rota histórica com quadratura, ponha \(A_0=[P_{600},U_{600}]\)
isométrico, \(F\) o acrescento Legendre e \(J=F^*U_{600}\).
A imersão usada pela S30 é
\[
V=(I-A_0A_0^*)F,\qquad S=[A_0R,V],\qquad
S^*S=\operatorname{diag}(R^*R,I-JJ^*).
\]
O cap justifica somente a parcela \(-c_pQ\) do minorante localizado.
A condição L2 ainda exige vincular a compressão do minorante
físico aos blocos matriciais usados na S30, por uma relação dirigida
como \(S^*T_{\rm GL}S\succeq M_{\rm comp}-eI\).
Isso envolve a cabeça V97, os recintos assinados dos cruzados,
as omissões, os termos localizados, as bandas \(\beta\) e os
restos GL24 e GL144. Um termo escalar físico se transforma com
\(S^*S\). Um débito de operador em coordenadas já aplica o erro
no espaço de saída. Os dois níveis devem ser distinguidos.

Para L3, com a partição **do mesmo operador** em cabeça \(H\),
cauda \(D\) e cruzado \(C\) da cabeça para a cauda, o objetivo
suficiente é
\[
D\succeq dI,\quad d>0,\qquad H-C^*D^{-1}C\succ0.
\]
A diagonal \(D\) física positiva da S32 é utilizável com essa
partição da forma física. Se \(T_{\rm GL}\preceq W\), um piso de
\(Q_{1050}WQ_{1050}\) não implica por ordem de Loewner um piso de
\(Q_{1050}T_{\rm GL}Q_{1050}\). Uma prova usando o minorante deve
certificar a própria diagonal e o próprio cruzado do minorante,
ou uma desigualdade dirigida entre os blocos ou formas completos.
A congruência certificada da cabeça finita de \(N=1000\) e os
débitos do corte \(N=3600\) não fecham o Schur de \(N=1050\).

Dois orçamentos podem ser conduzidos em paralelo. Na rota
localizada preservam-se as cargas \(PDP\), o cap em \(Q\) e a
separação de borda V85. Na rota física, os sinais de Fourier e a
normalização têm de coincidir com o núcleo exato, enquanto as
translações são debitadas uma vez. Se o 23 já está na soma de
deslocamentos, a reserva de Young da borda cobre o mesmo termo
e fica fora dessa segunda rota. O cap V87 já representa perda das
mesmas translações regulares quando aplicado ao símbolo deslocado.
O débito espacial \(c\) é uma cota de forma para funções com suporte
em \([-a,a]\). A cota não é uma majorante ponto a ponto do símbolo
trigonométrico e não pode ser aplicada automaticamente às partes
de \(K_pf\) recortadas em frequência.

## Premissas pendentes

- Autenticar um enunciado de S27B com \(B_{\mathrm{hist}}\), o seu
  domínio e o certificado \(4/25\), caso se pretenda reutilizar a rota.
- Autenticar os canais S28 e a decomposição da mesma forma, ou fechar
  o teste residual independente com colunas e métrica físicas.
- Identificar a norma ou a relação de Loewner de cada bloco da S30
  com a compressão de \(T_{\rm GL}\), inclusive quadratura, omissões,
  projeção e resíduos.
- Para o corte 1050, obter a cabeça e os cruzados validados do mesmo
  operador cujo piso diagonal de cauda será usado.
- Certificar de modo estrito o complemento \(H-C^*D^{-1}C\).
- Vincular à largura e ao domínio pretendidos qualquer resultado
  de uma representação espectral posterior antes de usar a sua
  positividade ou os seus débitos em outra cadeia.

Mantêm-se \(\mathrm{L2\_certified=false}\),
\(\mathrm{L3\_certified=false}\) e \(\mathrm{RH\_certified=false}\).

[Prova S32](../NUMERIA_V186S32/PROOF.md) ·
[Replay do cap](../NUMERIA_V186S32/evidence/CAP.json) ·
[Controle sem projeção](../NUMERIA_V186S32/evidence/UNPROJECTED.json) ·
[Proveniência S32](../NUMERIA_V186S32/PROVENANCE.md) ·
[Replay V186-M](https://github.com/jbarumby/scicalc/actions/runs/49146254803) ·
[Prova S30](../NUMERIA_V186S30/PROOF_V186S30.md) ·
[Prova S31](../NUMERIA_V186S31/PROOF.md)
