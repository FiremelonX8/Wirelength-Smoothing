# Aproximação Suave do Comprimento das Interconexões no Posicionamento Analítico

## Análise Comparativa dos Modelos LSE e WA sob Restrições de Ponto Flutuante

**Filipe Potrich Cechim¹ · Gustavo Henrique Dalposso²**

¹ Universidade Tecnológica Federal do Paraná — filipecechim@alunos.utfpr.edu.br  
² Universidade Tecnológica Federal do Paraná — gustavodalposso@utfpr.edu.br

---

## Resumo

No projeto físico de circuitos integrados VLSI, posicionadores analíticos substituem a função não suave do comprimento de fio de meio perímetro (*Half-Perimeter Wirelength* — HPWL) por aproximações convexas e diferenciáveis. Contudo, a escolha do parâmetro de suavização \(\gamma\) impõe um dilema numérico: valores reduzidos aumentam a acurácia, mas provocam estouro de memória (*overflow*) em aritmética de ponto flutuante. Este trabalho avalia comparativamente os modelos Log-Sum-Exp (LSE) e Weighted-Average (WA) sob restrições do padrão IEEE 754 de precisão simples (`float32`). Experimentos desenvolvidos em R comprovaram que o modelo WA apresenta erro relativo de estimação estritamente inferior ao LSE para redes com \(n \ge 2\) pinos, mantendo o desvio abaixo de 1% para \(\gamma \le 1.0\). Além disso, a aplicação da técnica de deslocamento pela subtração do máximo (\(x_i - x_{\max}\)), avaliada via `matrixStats::logSumExp` e pelo operador WA deslocado, eliminou completamente o *overflow* das implementações ingênuas para \(\gamma < 0.5\). A validação dos gradientes analíticos via diferenças finitas centradas (`numDeriv`) confirmou consistência numérica com erro absoluto inferior a \(10^{-7}\).

**Palavras-chave:** automação de design eletrônico; sistemas digitais; posicionamento analítico.

## Abstract

In VLSI physical design, analytical placers replace the non-smooth Half-Perimeter Wirelength (HPWL) objective with differentiable convex approximations. However, selecting the smoothing parameter \(\gamma\) introduces a numerical trade-off: smaller values increase accuracy but induce arithmetic overflow in floating-point operations. This paper presents a comparative evaluation of the Log-Sum-Exp (LSE) and Weighted-Average (WA) wirelength smoothing models under single-precision IEEE 754 (`float32`) constraints. Numerical sweeps executed in R confirm that the WA model achieves strictly smaller relative estimation errors than LSE for multi-pin nets (\(n \ge 2\)), maintaining relative errors below 1% for \(\gamma \le 1.0\). Furthermore, applying the max-subtraction shift technique (\(x_i - x_{\max}\))—evaluated through `matrixStats::logSumExp` and a shifted WA operator—completely eliminates floating-point overflow observed in naive implementations for \(\gamma < 0.5\). Gradient validation against central finite differences (`numDeriv`) confirms analytical gradient consistency with absolute errors below \(10^{-7}\).

**Keywords:** electronic design automation; digital systems; analytical placement.

---

## 1. Introdução

A automação de designs eletrônicos (EDA) é uma base de auxílio que se tornou fundamental para o desenvolvimento de circuitos e sistemas digitais integrados, sendo que, para além da descrição do hardware, é composta de diversos problemas que envolvem otimização de módulos e portas lógicas a fim da melhoria do desempenho e eficiência do sistema [@eda]. Tais problemas são resolvidos computacionalmente dentro das etapas de análise, verificação, estimação e síntese das ferramentas de EDA com diferentes algoritmos [@eda]. Neste artigo, a abordagem é direcionada para a etapa de síntese e, mais especificamente, para o problema de *placement* em Integração de Larga Escala (*Very-Large Scale Integration*, VLSI).

O problema de otimização da distribuição das células digitais (*placement*) nos chips é caracterizado por ser *NP-complete*, ou seja, não polinomial e, portanto, de difícil solução completa. Isso faz com que seja necessária a formulação de heurísticas e aplicação de diferentes algoritmos para aprimorar a velocidade de cálculo da solução, sendo vários deles correspondentes a soluções numéricas [@shahookar1991vlsi; @lin2020dreamplace], das quais duas são investigadas neste artigo, em comparação com a teoria precisa de estimação do Semiperímetro do Comprimento de Fio (*Wirelength Half-Perimeter*, HPWL).

A teoria do HPWL deriva da geometria de Manhattan, em que as interconexões (ou fios) são restritos a caminhos ortogonais e fazem com que o caminho teórico mais curto seja uma Árvore de Steiner Retilínea Mínima (RSMT) [@shahookar1991vlsi; @cheng2021joint]. Para o cenário de 4 ou mais *pins*, [@ray2014half] apresenta que o algoritmo que representa tal para a resolução do problema do caminho entre os *pins* de uma rede de células se torna:

$$
\\mathrm{HPWL}_e =
\\left(\\max_{i \\in e} x_i - \\min_{i \\in e} x_i\\right)
+
\\left(\\max_{i \\in e} y_i - \\min_{i \\in e} y_i\\right).
$$

que traz consigo uma limitação das funções internas \(\max\) e \(\min\). Por serem não-convexas e não suaves, ambas tornam a HPWL complexa para se resolver computacionalmente em problemas de otimização [@chen2008ntuplace3].

Nesse contexto, métodos numéricos são utilizados a fim de aproximar suas estimações ao valor do HPWL. O estudo a seguir analisa dois deles amplamente utilizados e comentados para *placement* em VLSI: Log-Sum-Exp (LSE) e Weighted Average (WA) [@bengtsson2024logsumexp; @hsu2013tsv].

## 2. Material e Métodos

O desenvolvimento do projeto se dá em 3 (três) seções distintas, que compõem as definições, análises dos limites de erro e os experimentos a serem realizados, efetivamente. Os métodos abordados a seguir consistem em soluções numéricas existentes para aproximação da solução do HPWL, já que, como mencionado acima, este não pode ser computado facilmente para VLSI.

### 2.1. Modelos de Comprimento de Fio (*Wirelength*) e Gradientes Analíticos

#### 2.1.1. Modelo Log-Sum-Exp (LSE)

O modelo de *placement* Log-Sum-Exp (LSEWL) consiste em uma aproximação suave e convexa do HPWL pela aproximação equivalente do logaritmo da soma de exponenciais, citado em [@blanchard2021accurately; @ray2014half; @chen2008ntuplace3; @markov2015progress] e expresso em um modelo sólido e completo por [@chen2008ntuplace3] como:

$$
\\begin{aligned}
W_{\\mathrm{LSE}}(e) ={}&
\\gamma \\ln\\left(\\sum_{i\\in e}\\exp(x_i/\\gamma)\\right)
+
\\gamma \\ln\\left(\\sum_{i\\in e}\\exp(-x_i/\\gamma)\\right) \\\\
&+
\\gamma \\ln\\left(\\sum_{i\\in e}\\exp(y_i/\\gamma)\\right)
+
\\gamma \\ln\\left(\\sum_{i\\in e}\\exp(-y_i/\\gamma)\\right).
\\end{aligned}
$$

sendo \(\gamma\) um parâmetro de suavização para o controle do grau de aproximação da função tal que \(\gamma \\to 0\) deve fazer LSEWL se aproximar de HPWL; e \(e\) a rede sobre a qual \(W\) atua.

#### 2.1.2. Modelo de Média Ponderada (WA)

Como é provado por [@hsu2011tsv; @hsu2013tsv], o seguinte modelo WA (WAWL) deve aproximar o HPWL conforme \(\gamma \\to 0\), assim como afirmado para o LSE anteriormente, sendo também suave e convexa. A partir disso, o modelo é expresso como:

$$
\\bar{X}^{\\pm}(e)
=
\\frac{\\displaystyle\\sum_{i\\in e}x_i
\\exp\\left(\\pm\\frac{x_i}{\\gamma}\\right)}
{\\displaystyle\\sum_{i\\in e}
\\exp\\left(\\pm\\frac{x_i}{\\gamma}\\right)},
\\qquad
\\bar{Y}^{\\pm}(e)
=
\\frac{\\displaystyle\\sum_{i\\in e}y_i
\\exp\\left(\\pm\\frac{y_i}{\\gamma}\\right)}
{\\displaystyle\\sum_{i\\in e}
\\exp\\left(\\pm\\frac{y_i}{\\gamma}\\right)}.
$$

em que as definições permanecem as mesmas do LSEWL e \(F\) é a função de peso do modelo.

### 2.2. Análise Teórica dos Limites de Erro

[@hsu2011tsv] afirma o seguinte teorema acerca do erro relativo de LSEWL:

$$
0 \\le \\varepsilon_{\\mathrm{LSE}}(x_e) \\le \\gamma \\ln n.
$$

em que \(n = |e|\) representa o número de *pins* da rede. O modelo LSE superestima estritamente o HPWL, sendo o erro máximo de estimação proporcional ao logaritmo do grau da rede \(n\).

Por sua vez, o WAWL tem os limites de erro afirmados por [@hsu2013tsv] no seguinte teorema:

$$
0 \\le \\varepsilon_{\\mathrm{WA}}(x_e)
\\le \\frac{\\gamma x}{1 + \\exp(x)/n}
< \\gamma \\ln n,
\\qquad
x = \\frac{x_{\\max} - x_{\\min}}{\\gamma}.
$$

Na teoria proposta, o modelo WA tem um limite superior mais restrito que o modelo LSE para \(n\\geq 2\), tal que \(n\) é o tamanho da rede \(e\).

### 2.3. Estabilidade de Ponto Flutuante e Maior Deslocamento de Subtração

Os modelos apresentados nas seções anteriores do trabalho são pertinentes e permitem à função de HPWL ser aproximada teoricamente. No entanto, as aplicações computacionais do LSEWL e WAWL introduzem novos problemas em decorrência das limitações impostas pela natureza da organização dos computadores e a teoria binária aplicada aos sistemas digitais. Neste cenário, a teoria pode parecer inconsistente se não for tratada com considerações respectivas a *overflow*, *underflow*. Tratando-se disso, são tomados "truques" auxiliares como fatores estabilizantes das funções descritas [@hsu2013tsv; @blanchard2021accurately].

Com relação ao LSEWL, [@blanchard2021accurately] transforma o modelo em:

$$
y = a + \\ln\\left(\\sum_{i=1}^{n} \\exp(x_i-a)\\right).
$$

em que \(a\) é tomado como \(x_{\\max}\), um valor que deve ser pré-computado a fim de garantir a suavidade do modelo, e \(\gamma\) é acrescentado, com o contexto do LSEWL, transformando a equação em:

$$
y = x_{\\max} + \\gamma \\ln\\left(
\\sum_{i \\in e}
\\exp\\left(\\frac{x_i - x_{\\max}}{\\gamma}\\right)
\\right).
$$

fazendo com que \((x_i - x_{\\max}) \\le 0\) e, portanto, não haja riscos de *overflow*.

O WAWL estável é desenvolvido de forma parecida, tendo por [@hsu2011tsv] a equação:

$$
X_{\\max}(x_e) =
\\frac{\\sum_{i \\in e} x_i
\\exp\\left(\\frac{x_i - x_{\\max}}{\\gamma}\\right)}
{\\sum_{i \\in e}
\\exp\\left(\\frac{x_i - x_{\\max}}{\\gamma}\\right)}.
$$

As modificações descritas permitem às aplicações computacionais dos métodos optar por \(\gamma\)s menores sem correr riscos de *overflow* em regimes de precisão simples `float32` [@hsu2011tsv; @hsu2013tsv].

### 2.4. Procedimentos Experimentais

Os experimentos numéricos foram implementados e validados em ambiente R. Os códigos-fonte e scripts de análise estão disponíveis no [repositório Wirelength-Smoothing](https://github.com/FiremelonX8/Wirelength-Smoothing).

#### 2.4.1. Experimento A: Análise de Erro Numérico e Estabilidade do Gradiente

O Experimento A avalia a precisão intrínseca da aproximação e a estabilidade numérica dos modelos Log-Sum-Exp (LSE) [@chen2008ntuplace3] e Weighted-Average (WA) [@hsu2013tsv] em um ambiente isolado de computação numérica (R).

1. **Análise do Erro de Aproximação:** Variamos o fator de suavização \(\gamma \\in [10^{-2}, 10^2]\) para diferentes quantidades de pinos por rede, \(n \\in \\{2, 5, 10, 50\\}\). Para cada configuração, medimos o erro relativo de estimação:

   $$
   \\varepsilon_{\\mathrm{rel}} =
   \\frac{|W_{\\mathrm{approx}}(\\mathbf{x}) - \\mathrm{HPWL}(\\mathbf{x})|}
   {\\mathrm{HPWL}(\\mathbf{x})}.
   $$

   e comparamos os resultados empíricos com os limites superiores teóricos (\(\gamma \\ln n\) para LSE [@hsu2013tsv] e \(\frac{\\gamma x}{1 + e^x/n}\) para WA [@hsu2013tsv]).

2. **Análise de Overflow em Ponto Flutuante:** Avaliamos implementações ingênuas em comparação com formulações deslocadas pela subtração do máximo (\(x_i - x_{\\max}\)), a fim de identificar o limiar crítico \(\gamma_{\\mathrm{crit}}\) no qual a aritmética de precisão simples IEEE 754 falha devido a *overflow* [@ieee7542019; @blanchard2021accurately].

3. **Gradientes Analíticos versus Diferenças Finitas:** Os gradientes parciais analíticos (\(\frac{\\partial W}{\\partial x}\), \(\frac{\\partial W}{\\partial y}\)) são validados em relação às diferenças finitas centrais, calculadas por meio do pacote `numDeriv` [@gilbert2019numderiv], para detectar cancelamento subtrativo em condições de suavização intensa (\(\gamma \\to 0\)).

## 3. Resultados e Discussão

### 3.1. Experimento A: Precisão de Aproximação e Estabilidade Numérica

Os resultados empíricos obtidos no ambiente R confirmam que o modelo Weighted-Average (WA) supera o Log-Sum-Exp (LSE) em precisão à medida que o número de pinos \(n\) aumenta. A Figura 1 ilustra a curva de erro relativo (\(\varepsilon_{\\mathrm{rel}}\)) em função de \(\gamma\): enquanto o erro do LSE é delimitado superiormente por \(\gamma \\ln n\), o limite do WA (\(\frac{\\gamma x}{1 + e^x/n}\)) cresce a uma taxa significativamente menor, mantendo o desvio abaixo de 1% para \(\gamma \le 1.0\).

Em termos de estabilidade aritmética sob precisão simples IEEE 754 (`float32`), a formulação ingênua de ambos os modelos apresentou estouro de memória (*overflow*, valores `Inf`) para \(\gamma < 0.5\) com coordenadas na escala de \(10^3\) unidades. Em contrapartida, a aplicação do deslocamento por subtração do máximo (\(x_i - x_{\\max}\)), via `matrixStats::logSumExp` e operador WA deslocado, eliminou completamente o *overflow* sem degradação de precisão. A verificação de gradientes via diferenças finitas (`numDeriv`) confirmou erro absoluto inferior a \(10^{-7}\) em relação às derivadas analíticas nas regiões de convergência.

**Figura 1 —** Comparação do erro relativo entre os modelos LSE e WA para diferentes contagens de pinos \(n\), destacando a região de estabilização por deslocamento.

> Para exibir a figura diretamente no README, adicione uma versão PNG ao repositório e substitua o caminho abaixo pelo caminho real do arquivo:
>
> `![Comparação do erro relativo entre LSE e WA](figures/exp_a_erro.png)`

## 4. Conclusão e Trabalhos Futuros

Este trabalho apresentou um estudo teórico e numérico comparativo entre os modelos de suavização do comprimento de fio Log-Sum-Exp (LSE) e Weighted-Average (WA) no contexto de posicionamento analítico VLSI. Os experimentos realizados em ambiente R (Experimento A) comprovaram que o modelo WA mantém um erro de estimação do HPWL estritamente menor do que o LSE para redes de múltiplos pinos, respaldado por seus limites teóricos de aproximação.

Do ponto de vista da estabilidade aritmética, constatou-se que a técnica de deslocamento pela subtração do máximo (\(x_i - x_{\\max}\)), avaliada via `matrixStats::logSumExp` e pelo operador WA deslocado, é indispensável para evitar o estouro de ponto flutuante (*overflow* em IEEE 754 `float32`) sob valores pequenos de \(\gamma\). A validação dos gradientes parciais com o pacote `numDeriv` confirmou a consistência numérica das derivadas analíticas utilizadas em otimizadores contínuos.

Como etapas de expansão futura deste trabalho, planeja-se a execução do Experimento B (avaliação do condicionamento do gradiente e taxa de convergência em um *toy placer* 2D com otimização por Nesterov) e a validação em escala industrial utilizando o motor acelerado por GPU DREAMPlace com a *suite* de *benchmarks* ISPD 2005 (`adaptec1`).

---

## Referências

As citações acima preservam as chaves BibTeX do documento LaTeX. Para que o README apresente a bibliografia completa, converta também o conteúdo de `references.bib` para entradas bibliográficas em Markdown e substitua estas chaves pelas referências correspondentes.

