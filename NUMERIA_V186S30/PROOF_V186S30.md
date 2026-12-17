# NUMERIA–RIEMANN V186S30 — matriz real K400 e Schur 150+250

## Resultado e escopo

Esta etapa continua a S27C do Codex (commit 2f8d318a98755241bbcefd18db093b7534c3a25f). Recupera os dois pacotes de transformação faltantes, S20 e S24, e o fator candidato de V108. S29 e S27C realizaram consolidações distintas da mesma quadratura: os quatro arquivos NMRD1 de soma são **idênticos byte por byte**, não apenas aproximadamente iguais. São 254 painéis discretos, 36.576 nós GL144 e 128.524.000 recintos processados nos runs; 95 painéis têm tratamento analítico separado. S30 não refaz os 36.576 cálculos Bessel locais.

Para cada paridade foi construída a matriz real K400 do minorante histórico finito N=1000 (612+400=1012 coordenadas por paridade), no reticulado de passo 2^-768. O certificado de Schur real 150+250 passou nas duas paridades. A positividade é condicional à identidade do operador suficiente e às premissas analíticas históricas. A cauda eliminada na cadeia S14–S16 é a posterior a N=3600, não a posterior a N=1000. Não é demonstrada a Hipótese de Riemann; L2 e L3 continuam abertos.

## 1. Admissão e proveniência

Os ZIPs locais S20/S24/S26 conferem exatamente com os hashes identificados pelo Codex. Verificamos 63+136+21 membros por comparação exata com as cópias extraídas. Os resultados de preflight em Python normal e -O são idênticos. Os quatro blocos reais da montagem S27C (run 50135794858, artefato 17154072473) e S29 (run 50135468535, artefato 17155586836) conferem por arquivo, inclusive a compressão determinística. Os arquivos de transformação, Gram e testemunhas S20/S24 foram recuperados, não inferidos a partir de recibos.

O fator triangular exato diádico R, 612 x 612 por paridade, foi recuperado de run 49460195371, artefato 16841313445, com hash do ZIP 1c766657ad1b5946232969fdc7528e8e302271a8d0c3893fe84e5be1cc03cc35 e hash do membro fcbd11caa46ecda028944f2477325593722317989c279134a204793f1d7f7d40. J3600 vem do artefato 16934648325 (run 49655951573), ZIP 86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a e membro 38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82.

## 2. Montagem histórica e extensão

O bloco bruto da extensão é B (762 x 250) e D_new (250 x 250). Separamos as primeiras 612 linhas B0 e as 150 linhas B1. A transformação real é C_new=R^T B0. O bloco C completo é [C_old,C_new]; o bloco D completo tem D_old no canto superior, B1 no cruzado, seu transposto no cruzado inferior e D_new no final. Nenhum cruzado é descartado.

Com nu=||R||_F², normalizamos Z=2^-k R C, com 2^(2k)>=nu. O código histórico S24 determina k; S30 verifica a igualdade do k para as colunas antigas e novas. Calcula CC=C^T C e ZZ=Z^T Z em produtos de extremos inteiros com arredondamento dirigido a 768 bits. Comparamos cada prefixo 150 x 150 aos checkpoints S24 e preservamos esses recintos certificados. As dimensões e simetria são verificadas. Foram realizados 131 controles independentes para R^T B0, 130 para RC e 134 para os Grams (395 por paridade; total 790); os kernels GMP completos foram executados uma vez, não se afirma uma segunda reconstrução integral independente em modo -O.

A métrica projetada é G=I-JJ^T usando as primeiras 400 linhas de J3600. O bloco métrico cruzado é -J_old J_new^T. O teste 12 x 12 I-J^T J por Gershgorin dirigido dá pisos superiores a 0,7863681692 e 0,7835292326. O recálculo dirigido de todo G150 na rotina refresh_metric.py produziu zero entradas alteradas na reconstrução da cabeça K150, mas a testemunha antiga foi mesmo assim revalidada sobre a matriz corrente.

## 3. Minorante direcional

Adotamos a mesma orientação e normalização S24, theta=9/10. Sejam gamma (piso da cabeça transformada), e (débito escalar total), c (coeficiente escalar), a=gamma-e, h=theta*a/nu e b=a-h*nu. São verificados a>0, b>0 e c>h>=0. Para uma matriz cabeça que satisfaz A_h >= aI-h R^T R, a identidade da resolvente e 0<=R^T R<=nu I implicam

    A_h^-1 <= (1/a) I + h/(a b) R^T R.

Para x no espectro de R^T R, (a-hx)^-1=1/a+hx/[a(a-hx)]<=1/a+hx/(ab). Logo o Schur da cabeça de 612 coordenadas domina

    K400 = D + (c-h) G - e I - CC/a - [h 2^(2k)/(a b)] ZZ.

Os recintos de K400 são calculados sempre por aritmética dirigida. Interpretamos positividade para todas as matrizes reais simétricas contidas no recinto, não positividade Loewner de uma matriz formada apenas pelos extremos inferiores. A fórmula é a mesma de S24 e os quatro coeficientes racionais foram reconstituídos exatamente dos arquivos de origem. O termo de polo localizado permanece na cabeça histórica de 612 coordenadas, sob essa identificação; S30 não fornece nova prova independente da localização ou do polo.

## 4. Schur em dois níveis, real

Escreva K400=[[A,C],[C^T,D]], com A de ordem 150. Seja W a testemunha triangular inferior exata S24, escalada por 2^-40. Revalidamos W A W^T >= gI, g>0, na matriz corrente. Dessa desigualdade segue A^-1 <= W^T W/g. Assim o complemento verdadeiro domina

    S250 = D - (WC)^T(WC)/g.

A multiplicação e divisão de intervalos são exatas por extremos inteiros: W A W^T tem escala 2^-848; WC tem escala 2^-808; seu Gram tem escala 2^-1616. Dividir seus extremos pelo piso inteiro g0 (escala 2^-848) e arredondar para fora dá o recinto do débito no reticulado 2^-768. A testemunha triangular V250 é proposta por Cholesky de ponto médio; sua invertibilidade triangular e o piso de Gershgorin de V250 S250 V250^T são verificados exatamente. O ponto flutuante não decide positividade.

| Paridade | Piso W150 A W150^T (aprox.) | Piso V250 S250 V250^T (aprox.) | h físico condicional (aprox.) |
|---|---:|---:|---:|
| par | 0,9999999999348261 | 0,9999999998993415 | 6,984974296458521e-113 |
| ímpar | 0,9999999999400344 | 0,9999999999003982 | 2,1379496492760894e-108 |

Os pisos perto de 1 são de congruências precondicionadas, não autovalores da forma física. Os h acima mantêm a normalização e as premissas históricas. Os valores exatos estão nos recibos.

## 5. Débitos uniformes: o que a recuperação S14–S16 resolve

Os pacotes S14, S15 e S16 foram recuperados com identidade SHA-256. Reexecutamos a auditoria dos quatro arquivos de trace da última banda, e a cadeia aritmética inteira de d6, de, d7 e das omissões, em modo normal e -O. Os resultados são byte idênticos. Para V_N=(I-A0 A0^*)F_N, F_N isometria Legendre, a condição Q600 V_N=V_N e a contração de V_N implicam ||V_N^* k_t||<=||Q600 k_t||. Assim o débito das 95 omissões é independente da dimensão: para cada grupo de comprimento L e cota M² de ||Q600 k_t||², com |m|<=22 e pesos positivos,

    ||C_om|| <= 22 L ||R||_F M,
    ||D_om|| <= 22 L M²,
    ||[[0,C_om],[C_om^T,D_om]]|| <= ||C_om|| + ||D_om||.

Para S_N=[A0 R,V_N], a relação A0^* V_N=0 dá ||S_N||²<=max(nu,1). As seis primeiras bandas disjuntas podem usar max(beta'_j) E max(nu,1), onde E é o limite histórico da energia GL144. A borda usa beta'_e 48.000.000 max(nu,1). A última banda usa beta'_7(trace(T7 A0R)+250) porque a massa dos pesos é 250 e ||V_N^* k_t||²<=1. A soma exata reproduz o débito adicional S16: <0,000602204693 (par), <2,788248338e-8 (ímpar). As cotas das omissões são <1,147e-32 e <2,329e-35. Essa aritmética e a argumentação de contração valem para N=1000 na restrição do mesmo minorante com coeficientes de cauda N=3600.

Não resulta daqui um controle do complemento H_1000^perp. O débito de 1e-214 e o envelope analítico GL144, a identidade da fórmula explícita, a vinculação dos coeficientes beta, a identificação da cabeça histórica e os termos localizados são premissas herdadas e não foram demonstrados de forma independente. A restrição finita não demonstra positividade global.

## 6. Próximo alvo

Não repetir a agregação dos 254 painéis. S30 fornece a cabeça de ordem 1012 por paridade e um K400 certificado condicionalmente. Antes de ampliar mecanicamente para 3675, atacar a cauda a partir de N=1050 com os operadores de translação e Birman–Schwinger propostos em S27–S29. É preciso obter uma cota dirigida de inversa/resíduo e cruzado da cauda que seja compatível com o minorante: o corte N=3600 não pode ser simplesmente renomeado como 1050. Se for necessária nova extensão de 50 modos, preservar a cadeia 400+50, revalidar o testemunho corrente e construir o cruzado com a métrica, o polo e os débitos corretos. Não usar positividade de outra forma (por exemplo, a matriz compacta S29) como se fosse deste operador.

Status: positividade finita de K400 nos dois setores sob as premissas acima, Schur250 real executado e verificado; fechamento infinito não estabelecido, L2=false, L3=false, RH=false.
