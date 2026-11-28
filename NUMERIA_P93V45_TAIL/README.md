# P93-V.45 — complemento interno do teste direcional

Preserva o teste da V.40/V.44: corte exterior 3309, T=4500, theta=0, localização 600, largura racional original. O resultado não depende do andamento da V.44. As cotas são para a compressão da matriz direcional corrigida, não para seu complemento de Schur depois de eliminar a cabeça.

## Piso uniforme

Se g_N limita a concentração em [-T,T], a compressão da matriz base nos modos posteriores a N>=600 domina (2-c-18 g_N-72/(2N)!²)I. Para cada uma das sete bandas, g_j(3309) <= g0=3e-71 pela fórmula integrada de concentração da V.40, usando I0² <= exp e rho=33/25. Como a soma das Gram de bandas é <= I, ||W_3309|| <= 8(18² g0+(48/6618!)²). Os coeficientes históricos da correção direcional e de borda são respectivamente <9 e <2e-75; a norma quadrada do núcleo sinc no espaço inteiro é Omega/pi <600000 e epsilon <1e-207. Portanto subtrair esses custos escalares fornece um piso para o bloco interno D.

Para a concentração interna, usar a cota de Chebyshev integrada de transfer.py com z=aT(rho-1/rho). Substituir a por 1387/1000 no majorante 2 rho^(-4N) [exp(z/2)+(11/7)exp(z)/z]/[(rho-1/rho)(1-rho^-4)], pois exp(z)/z é crescente para z>1. O setor par majoriza o ímpar. exp é majorada por frações usando Taylor em 1 e a corda da função exponencial em [0,1]. O script verifica todas as comparações sem float.

| N interno | rho | g_N superior | piso D inferior | modos dispensáveis se o novo Schur fechar |
|---:|---:|---:|---:|---:|
|3135|1121/1000|0.0009|0.102|174|
|3137|563/500|0.00036|0.111|172|
|3150|1159/1000|0.0000004|0.1183|159|

## Acoplamento ainda necessário

Denote por M a cabeça direcional corrigida de 3309 e escreva M=[[A,B],[B^*,D]] no corte interno N. O termo W_3309 é uma soma de sete Gram de banda e uma constante diagonal. Assim ele pode ser combinado com o símbolo residual de cada banda; seu novo módulo é limitado por 19 (18+9*8*18²*g0<19). A penalidade localizada e os termos escalares não cruzam o corte interno. Os demais blocos cruzados são o polo e o termo de borda de posto um, cujo coeficiente w<2e-75. Se u é o vetor de borda na cabeça, a norma quadrada do vetor caudal é <=600000.

Com g_j(N) majorando a concentração no complemento para a banda j e G_j sua Gram na cabeça, Cauchy–Schwarz para os nove termos fornece

B B^* <= W_in := 9 [19² sum_j g_j(N) G_j + (48/(2N)!)² I + w² * 600000 * u u^*].

Como D>=mu I, a condição adicional A-W_in/mu >0 é suficiente para M>0. Trata-se de um segundo Schur dentro da cabeça original, não de mudar o corte exterior. Os g_j podem ser majorados pela concentração em [0,right_j] usando a mesma fórmula com rho escolhido por banda. A montagem e a certificação dessa cabeça reforçada não foram executadas nesta fase. Um piso positivo de D não certifica o acoplamento, nem implica piso uniforme para todas as junções a partir de 600. Não há certificado integral do cruzamento de 16.

Replay: python -m NUMERIA_P93V45_TAIL.tail_floor; repetir com -O. As premissas analíticas e dados históricos permanecem os da V.40.
