# Cabeça direcional e comparação dos pisos

Use a cabeça V71 no corte completo de 3.230 modos por paridade e o certificado V78. Denote por \(M=\bigl(\begin{smallmatrix}A&C\\C^*&D\end{smallmatrix}\bigr)\) o minorante na meia-largura original \(a\). O orçamento da V71 fornece \(D\succeq\mu I\), \(CC^*/\mu\preceq W\) e \(H=A-W\), com \(\mu=0{,}569999999999\). A V75 verifica \(\|W\|<2\cdot10^{-9}\) e \(\|E\|<\tau=1/16000\) para \(E=D^{-1}C^*\). Se \(f=p+q\) nas coordenadas da cabeça e da cauda e \(z=q+Ep\), então

\[
\langle Mf,f\rangle\ge \langle Hp,p\rangle+\mu\|z\|^2,
\qquad
\|p\|^2+\|z\|^2\ge (1+\tau)^{-2}\|f\|^2.
\]

## Auditoria da V77

A dilatação unitária tem razão \(1+h\). Ponha \(u=h/(1+h)\), \(A_q=2\log p/\sqrt q\) para \(q=p^k\) e \(S(t)=\sum_q A_q\log(q)\sin(t\log(q))\). Para \(t\ge0\), Taylor dá

\[
\sum_q A_q[\cos((1-u)t\log q)-\cos(t\log q)]
\le u t S(t)+25u^2t^2.
\]

O sinal do lado esquerdo corresponde à perda, pois a soma dos cossenos é subtraída na forma. Se \(S(t)<0\), então \(utS(t)\le0\). Se \(S(t)\ge0\), então \(utS(t)\le htS(t)\). Por isso o majorante \(ht[S(t)]_+ +25h^2t^2\) preserva a soma assinada até tomar a parte positiva. A reflexão para \(t<0\) usa a paridade de \(tS(t)\). Acima de \(\Omega=10^7\), usa-se a reserva espectral da forma original antes de descartá-la, conforme a V77.

Seja \(V\) a soma de \(28I\) com a compressão Fourier do multiplicador \(t[S(t)]_+ +25h_{\max}t^2\) nas frequências positivas até \(\Omega\), estendido par, onde \(h_{\max}=10^{-18}\). Temos \(28I\preceq V\preceq BI\), \(B=230000029\), e a perda total é no máximo \(h\langle Vf,f\rangle\). As duas aplicações de Young da V77 dão

\[
H_{77}(h)=H-h(2PVP+4B\tau^2I),
\qquad
W_{(1+h)a}(U_h f)\ge\langle H_{77}(h)p,p\rangle+(\mu-4hB)\|z\|^2.
\]

Os pisos devem ser comparados pelas desigualdades de Loewner

\[
H-h(2B+4B\tau^2)I\preceq H_{77}(h)
\preceq H-h(56+4B\tau^2)I.
\]

Se \(H\succeq\alpha I\), o lado esquerdo certifica o piso inferior \(\alpha-h(2B+4B\tau^2)\). Para converter a desigualdade da direita em uma cota superior do menor autovalor, é preciso um teto certificado para \(\lambda_{\min}(H)\), por exemplo um quociente de Rayleigh dirigido. O piso \(\alpha\) sozinho não fornece esse teto. Um resultado inconclusivo para a cabeça corrigida tampouco estabelece negatividade da forma de Weil.

No certificado V78, os pisos absolutos par e ímpar são aproximadamente \(1{,}0386611780\cdot10^{-80}\) e \(1{,}7119245091\cdot10^{-76}\). Com o menor deles, a via escalar da V77 garante \(h\approx2{,}2576765894\cdot10^{-89}\), ou \(ah\approx3{,}1982397198\cdot10^{-89}\), deixando piso \(5{,}1926567878\cdot10^{-81}\) para a forma. Usar apenas \(\|V\|\le B\) na via direcional garante \(h\approx1{,}1289793902\cdot10^{-89}\) para o mesmo piso. A cota de 444 por unidade de \(h\) da V77 refere-se ao modo constante. Ela não controla os menores autovalores nem todas as direções da cabeça. [V77](../NUMERIA_P93V77/README.md) · [Certificado V78](evidence/v78/crossing.json)

## Débito direcional com o orçamento de Schur

O mesmo \(W\) da V71 satisfaz \(E^*E=CD^{-2}C^*\preceq W/\mu\). Aplicar Young a \(V^{1/2}p-V^{1/2}Ep\) dá, para todo racional \(s>0\),

\[
\|V^{1/2}(P-E)p\|^2\le (1+s)\langle PVPp,p\rangle
+(1+s^{-1})\frac{B}{\mu}\langle Wp,p\rangle.
\]

Agora use \(f=(P-E)p+z\). Para \(h>0\) escolha o segundo parâmetro de Young \(2hB/(\mu-2hB)\). O custo em \(z\) fica em \(\mu/2\), e o débito na cabeça fica em

\[
h\frac{\mu}{\mu-2hB}
\left[(1+s)PVP+(1+s^{-1})\frac{B}{\mu}W\right].
\]

A desigualdade para \(h=0\) vale diretamente. Essa forma conserva as direções do orçamento espectral \(W\) e permite pesar separadamente o custo de \(PVP\). O módulo `directional_budget` calcula os fatores e os pisos em frações exatas. Para uma direção normalizada usa limites superiores dirigidos de \(\langle PVPp,p\rangle\) e \(\langle Wp,p\rangle\). No modo constante, os limites publicados de 220 e \(2\cdot10^{-9}\), respectivamente, com \(s=1/16\) e \(h=10^{-83}\), dão débito por unidade de \(h\) menor que 248 e preservam uma margem positiva nessa direção com cauda arbitrária. Esse cálculo satisfaz uma condição por direção. Certificar uma largura maior por esta via requer recintos uniformes em um subespaço com controle do complemento, ou a verificação da cabeça corrigida completa.
