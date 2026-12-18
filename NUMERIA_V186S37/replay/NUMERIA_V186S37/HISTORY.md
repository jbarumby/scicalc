# V186S37 — Vínculo físico da matriz histórica S30

## 1. Enunciados de identidade distintos

Fixe o intervalo histórico $[-a,a]$ e uma paridade $p$. Nas convenções
da S32, $K_p$ é a transformada de cosseno ou seno no semieixo, com fator
$1/\sqrt{\pi}$. Para $q=r^k\le 23$, a multiplicação pelo termo
$2\log(r)\cos(t\log q)/\sqrt q$ em frequência corresponde, no mesmo
espaço físico, à soma das duas translações truncadas por $\pm\log q$.
O termo inteiro tem sinal negativo. A digama física é
$\alpha(t)=\Re\psi(1/4+it/2)-\log\pi$. O polo é
$2(-1)^p v_p v_p^*$, com $v_p$ a projeção na paridade de $e^{x/2}$.
A S32 demonstrou a fórmula explícita no domínio logarítmico, usando
suavização compacta, a contagem local incondicional de zeros e
continuidade da soma. O operador físico cresce como $\log t$ em
modulações de funções suaves de suporte fixo. As translações e o
polo são limitados. Assim uma igualdade global entre o operador
físico e o minorante histórico limitado seria impossível.

A relação relevante é uma **minoração** da forma física pela versão
histórica autenticada. Na cadeia V85–V87, o símbolo regular deslocado
é $s=\alpha-2-\sum_{q\le19}2\kappa_q\cos(t\log q)$. A constante $2I$
volta pela isometria de $K_p$. A cauda do símbolo conserva as cargas
da cabeça $P(\sum_i k_iD_i+D_X+16D_XQD_X)P$ e a carga $c_pQ$ no
mesmo projetor $P=P_{\rm loc}$, com $Q=I-P$. O primo 23 entra pela
minoração histórica de borda, com o seu funcional e sua reserva.
A combinação direta das treze translações na rota física S32
já representa esse primo e as doze potências regulares.

Na rota S30, escreva $A_0=[E_{600},U_{600}]$ isométrica, com
$U_{600}$ obtida projetando os doze momentos refinados em
$E_{600}^{\perp}$ e normalizando o Gram. Para $F$ formado pelos 400
modos Legendre seguintes, $J=F^*U_{600}$,
$V=(I-A_0A_0^*)F=F-U_{600}J^*$ e $S=[A_0R,V]$. Logo
$S^*S=\operatorname{diag}(R^*R,I-JJ^*)$. Para um mesmo operador
$T_{\rm GL}$ em todas as parcelas, o cruzado em coordenadas de
$S$ é $R^*A_0^*T_{\rm GL}V$. Isto fixa o único fator $R^*$.
Um débito escalar em coordenadas físicas aparece multiplicado
pelo Gram $S^*S$. Um débito já medido nessas coordenadas atua
como um múltiplo da identidade de coordenadas.

A matriz que se pretende vincular tem 1012 coordenadas por
paridade. Requer-se um recinto integral dirigido para
$S^*T_{\rm GL}S$, incluindo os termos da cabeça V97 e as
parcelas cruzadas e livres. Uma forma suficiente da ponte tem
$S^*WS\succeq S^*T_{\rm GL}S\succeq M_{\rm S30}-eI$,
com o mesmo orçamento exatamente uma vez. O certificado S30
trata o teste à direita de forma condicional. Um recibo de
estreita congruência numérica de $K400$ verifica essa matriz,
com suas premissas. A passagem para a forma física requer a
identificação anterior.

As fórmulas dos recintos devem cobrir as contribuições com os
mesmos intervalos, fase, paridade, peso e base projetada.
Em particular, a extensão analítica de $|K_pf|^2$ é
$K_pf(z)\overline{K_pf(\bar z)}$. A regra discreta de pesos
positivos para a massa arquimediana, as bandas $\beta$ e os
grupos do déficit usam seus próprios domínios de integração.
Os antigos erros GL144 são de operador físico. A perda GL24
é localizada na cabeça $P$, junto com as cargas ordinárias.
As 95 omissões da soma discreta têm um débito diferente do
erro contínuo da regra. A ponte de arredondamento dos
coeficientes $\beta$ é uma terceira diferença.

## 2. Por que a matriz K400 é um minorante de Schur

A S30 usa $\nu=\|R\|_F^2$, $a_s=\gamma-e>0$,
$h=9a_s/(10\nu)>0$, $b=a_s-h\nu>0$ e uma cabeça majorada
por baixo por $a_s I-hR^*R$. A majorante de inversa usada
é $L(x)=1/a_s+hx/(a_s b)$. Para $0\le x\le\nu$,
$$
L(x)-(a_s-hx)^{-1}
=\frac{h^2x(\nu-x)}{a_sb(a_s-hx)}\ge0.
$$

Quando $R$ é inversível de ordem 612, todos os autovalores
de $R^*R$ estão em $(0,\nu)$, pois cada um é positivo e
a soma é $\nu$. A perda dessa majorante é estrita em toda
direção não nula do cruzado $C$. Mesmo se a cabeça atingisse
o seu minorante $a_s I-hR^*R$, a desigualdade seria estrita
sobre os vetores $z$ com $Cz\ne0$. Por isso o bloco
$$
K400=D+(c-h)G-eI-\frac{C^*C}{a_s}
   -\frac{h}{a_sb}\,C^*R^*RC
$$
é um **minorante** de Schur. Ele tem dimensão 400 e já
subtrai débitos de eliminação e deslocamentos. O teste
150+250 verifica essa construção algébrica em recintos.
Essa dimensão e a perda da inversa excluem a leitura
de $K400$ como a própria cabeça física de ordem 1050.
Os recintos antigos para produtos Gram precisam representar
a mesma matriz exata. Uma sobreposição de recintos
é apenas uma checagem de coerência dessa identificação.

## 3. Espaços diferentes em S30 e S37

Ponha $E_n$ como o espaço dos primeiros $n$ polinômios
de Legendre da paridade. Se as hipóteses geométricas
históricas de $A_0,R$ forem válidas, a imagem da síntese
S30 é $E_{1000}+\operatorname{span}\{w_{b,j}\}$. Cada
$w_{b,j}$ é uma integral em banda compacta da densidade
refinada vezes $(t-b)^j k_{p,t}(x)$, com peso integrável.
As combinações dessas funções são inteiras em $x$ e
tendem a 0 na reta por Riemann–Lebesgue. Caso coincidam
com um polinômio no intervalo, a identidade holomorfa
obriga a coincidência inteira. O único polinômio que
atende ao decaimento é zero.

Assim, a interseção da imagem histórica com o espaço
puramente Legendre $E_{1050}$ é **exatamente $E_{1000}$**.
Isso vale nas duas paridades. A mudança exige incluir
os 50 modos restantes e tratar a base enriquecida de
maneira explícita. A restrição do certificado histórico a
$E_{1000}$ também depende da ponte de operador acima.
Os débitos herdados para eliminar a cauda posterior ao
corte $3600$ não eliminam $Q_{1050}$.

O cap $49/25$ foi validado no complemento de $P_{\rm loc}$.
A auditoria S32 integral fornece testemunhos Arb que
refutam a transferência para o complemento puramente
Legendre $Q_{1050}$ com a reserva de Young $1/16$.
A cota alternativa $\beta_{\rm S32}\gtrsim0{,}23681$
pertence ao operador auxiliar físico com piso
arquimediano $\max(\alpha,5)$ e as treze translações.
É utilizável na decomposição $W=B-U^*U$ com seus
próprios canais. A comparação com $B_{\rm hist}$ da
S27B e os canais da S28 requer autenticá-los.
O piso diagonal físico de $Q_{1050}WQ_{1050}$
e um piso para o minorante $Q_{1050}T_{\rm GL}Q_{1050}$
são afirmações diferentes na ordem de Loewner.

## 4. Quadratura contínua reavaliada de modo independente

Foram reavaliadas as 349 elipses da malha autenticada
e a regra positiva GL144. O código verificou ordem
estrita das 144 abscissas, a positividade dos pesos
e a inclusão dos 288 momentos exatos. Os intervalos
nos quais $\beta$ é constante são bordas da malha.
O hash da malha canônica é
3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539.
O documento V123 do qual veio a malha tem SHA-256
492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5.

Para um painel $[\ell,r]$ de comprimento $L$,
a elipse de Bernstein de parâmetro 4 tem altura
$15L/16$ e avanço horizontal $9L/16$ para fora do
painel. Na continuação holomorfa usa-se
$(\psi(1/4+iz/2)+\psi(1/4-iz/2))/2$.
Para os painéis em $[0,16]$, as partes reais das
duas digamas são positivas no interior da elipse.
Nos painéis seguintes use o deslocamento 8 na
recorrência da digama. Para a digama deslocada,
se $\Re w\ge x>0$ então o integral de Binet após
$\log w-1/(2w)$ tem módulo no máximo $1/(12x^2)$,
pois $|(w+iu)(w-iu)|\ge x^2$ para $u$ real.
Os oito termos da recorrência são limitados
por $16/(\ell-9L/16)$.
A parte oscilatória usa $|\cos(u+iv)|\le\cosh v$.
A energia de Fourier da função unitária fica
abaixo de $(2a/\pi)e^{2a|\Im z|}$, por
Cauchy–Schwarz no suporte. Os limites Arb de
módulo 100 e $10^{41}$ valem, respectivamente,
nos dois regimes, de comprimento total 16 e 4484.

A soma da cauda de Chebyshev desde grau 288 é
majorada por $8M/(3\cdot4^{288})$ em cada painel.
Tanto a integral como a quadratura têm massa $L$.
As duas operações concordam nos graus até 287,
logo o erro é no máximo $16LM/(3\cdot4^{288})$.
O argumento vale para todo vetor unitário e
certifica uma cota em norma de operador. A
avaliação nova a 128 bits deu cotas dirigidas
$9{,}66912\cdot10^{-129}$ para a regra regular,
$5{,}85518\cdot10^{-172}$ para a direcional com
o máximo histórico de $\beta$, e
$3{,}26449\cdot10^{-173}$ somando os tetos por
banda. Os extremos superiores anteriores
são expressões racionais no JSON. Não se trata
de uma estimativa da aritmética de montagem.

Autentiquei o arquivo V129 dos extremos MPFR de
$\beta$ e verifiquei a contenção dos sete racionais
exatos. Se a montagem usou coeficientes dentro
dos mesmos intervalos, seja $\delta_\beta$ a
diferença máxima com o racional exato. O cálculo
exato dá $\delta_\beta<9{,}16484\cdot10^{-275}$.
Como a quadratura não ponderada é positiva e
majora a norma em no máximo $1+e_{\rm GL}$,
a ponte em coordenadas físicas fica abaixo de
$\delta_\beta(1+e_{\rm GL})$. Nas coordenadas S30
multiplica-se essa desigualdade por
$\max(\|R\|_F^2,1)$. A condição verifica uma
ponte de valores depois de ligar os pesos,
jacobianos e coeficientes efetivamente usados.
As reservas GL144 ficam no orçamento original
se já foram pagas na perda histórica. A
validação integral dos recintos de montagem
segue como prova distinta da quadratura.

## 5. Autenticação e premissas abertas

Conteúdo rechecado nesta etapa por streaming inclui o ZIP S27C
de somas e seus quatro membros NMRD1 brutos, comparados aos
quatro hashes que a S30 registra. Isso certifica os bytes
das somas. Não recompõe a operação de cada um dos
36.576 nós GL144 incluídos.

| Insumo | Referência e SHA-256 |
| --- | --- |
| S30, recibo principal | Commit 8ffa8460c06bce245d6680110699a99ece3f2bf4, RESULTS_V186S30.json f711e5799648df08143c8fec082c1b9d15e9617eb1ded76b34eaed86189822f2 |
| S30, replay condicional | REPLAY.json f2c65963edd4a13778364bf2523b987f46ce93b7bfc45b6900ff9af0c1a94e21 |
| Fator candidato V108 | Artefato 16841313445, ZIP 1c766657ad1b5946232969fdc7528e8e302271a8d0c3893fe84e5be1cc03cc35, membro fcbd11caa46ecda028944f2477325593722317989c279134a204793f1d7f7d40 |
| Geometria J3600 | Artefato 16934648325, ZIP 86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a, membro 38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82 |
| Soma bruta S27C | Artefato 17154072473, 56289bd84623e309b797778d49a8220098b3adcedbaae9fdbe2e794586989454 |
| Consolidação S29 correspondente | Artefato 17155586836, 09e5357408eaeaa55ab2b84ac6160b9a4d21769c57b72f4aaa842bc7fe660aac |
| Preparação V97 | Artefato 16018465470, 4c2ee26a2e82351d3d849eb42c9dfad0dae14d64b5d448c37e1a4504f49da937, membro prepared.json.gz 1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82 |
| Reprodução integral V186-O da cabeça preparada | Artefato 16710388903, c26b4bbcb87ae1ce4259b06c7f04713b817d4439ba453bc4d8621989942fcbe4 |

Os metadados GitHub consultados retornaram os mesmos
transportes, ainda ativos na consulta, para V108, J3600,
S27C, S29 e V186-O. O diretório de trabalho não tinha
espaço para os ZIPs de 36 a 343 MB. Além da recuperação
dos recintos da cabeça e de $J,R$, o fechamento L2
precisa vincular cada parcela localizada e o polo
na base histórica, confirmar a aplicação afim dos
pesos a todos os recintos comparados e certificar
a correspondência de operador de $B,C,D$.
As duas consolidações históricas byte-idênticas
são evidência de transporte e agregação da
mesma fonte. A identidade da fonte exata exige
o teste analítico e de montagem correspondente.
O certificado do acoplamento em $N=1050$ é
uma prova separada.

A nova busca por referências S35/S36 no GitHub
consultou nomes de branches e textos de commits,
com resultados vazios. Isso deixa pendente a
autenticação dos originais S35/S36. Os controles
válidos de simetria, jacobiano e quadratura
podem ser incorporados por demonstração direta,
sem atribuí-los à execução da S36.

[Reprodução V186-O](https://github.com/jbarumby/scicalc/actions/runs/49188871434) · [Fator V108](https://github.com/jbarumby/scicalc/actions/runs/49460195371) · [Geometria J3600](https://github.com/jbarumby/scicalc/actions/runs/49655951573) · [Consolidação S27C](https://github.com/jbarumby/scicalc/actions/runs/50135794858) · [Consolidação S29](https://github.com/jbarumby/scicalc/actions/runs/50135468535)
