// Datos de ejemplos y parámetros
const RNA_DATA = {
    examples: {
        trna: {
            name: "tRNA (Phe)",
            sequence: "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA",
            description: "Transfer RNA Phenylalanine - classic cloverleaf structure"
        },
        "5s": {
            name: "5S rRNA", 
            sequence: "GUCUACGGCCAUACCACCCUGAACGCGCCCGAUCUCGUCUGAUCUCGGAAGCUAAGCAGGGUCGGGCCUGGUUAGUACUUGGAUGGGAGACCGCCUGGGAAUACCGGGUGCUGUAGGCUUU",
            description: "5S ribosomal RNA - essential component of large ribosomal subunit"
        },
        microrna: {
            name: "microRNA",
            sequence: "UGGAAUCUUUGAGUGACUUGGACAUCAGCAGGUACCGGUGCGUUGUGUCACGAUCAUCUCUCGAUCCUGGACGACUGGACGCCUU",
            description: "MicroRNA precursor - typical hairpin structure"
        }
    },
    energyParameters: {
        basePairs: {
            'GC': -3.4, 'CG': -3.4,
            'AU': -2.1, 'UA': -2.1, 
            'GU': -1.3, 'UG': -1.3
        },
        baseStack: {
            'GC_GC': -3.26, 'GC_CG': -3.42, 'GC_AU': -2.24,
            'AU_AU': -0.93, 'AU_GC': -2.24, 'AU_CG': -2.08,
            'GU_GU': -0.30, 'GU_AU': -1.33,
            'CG_GC': -3.42, 'CG_CG': -3.26
        },
        hairpinLoop: {
            minSize: 3,
            penalty: [0, 0, 0, 5.7, 5.6, 5.6, 5.4, 5.2, 5.0, 4.9, 4.8]
        },
        internalLoop: {
            asymmetryPenalty: 0.6,
            sizePenalty: 1.8
        },
        multiLoop: {
            initiation: 4.6,
            branch: 0.4,
            unpaired: 0.0
        }
    }
};

// Validador de secuencias RNA
class RNAValidator {
    static isValidSequence(sequence) {
        return /^[AUGC]+$/i.test(sequence);
    }
    
    static normalizeSequence(sequence) {
        return sequence.toUpperCase().replace(/T/g, 'U').replace(/\s+/g, '');
    }
    
    static validateLength(sequence, minLength = 10, maxLength = 200) {
        return sequence.length >= minLength && sequence.length <= maxLength;
    }
    
    static getSequenceStats(sequence) {
        const counts = { A: 0, U: 0, G: 0, C: 0 };
        for (let base of sequence) {
            if (counts.hasOwnProperty(base)) {
                counts[base]++;
            }
        }
        const gcContent = ((counts.G + counts.C) / sequence.length * 100).toFixed(1);
        return { ...counts, gcContent, length: sequence.length };
    }
}

// Modelo de energía termodinámica
class EnergyModel {
    constructor(temperature = 37) {
        this.temperature = temperature;
        this.RT = 0.001987 * (temperature + 273.15); // kcal/mol
        this.params = RNA_DATA.energyParameters;
    }
    
    canPair(base1, base2) {
        const pair = base1 + base2;
        return this.params.basePairs.hasOwnProperty(pair);
    }
    
    getPairEnergy(base1, base2) {
        const pair = base1 + base2;
        return this.params.basePairs[pair] || 0;
    }
    
    getStackingEnergy(pair1, pair2) {
        const stack = pair1 + '_' + pair2;
        return this.params.baseStack[stack] || 0;
    }
    
    getHairpinEnergy(size) {
        if (size < this.params.hairpinLoop.minSize) return Infinity;
        const penalties = this.params.hairpinLoop.penalty;
        return penalties[Math.min(size, penalties.length - 1)] || penalties[penalties.length - 1];
    }
    
    getInternalLoopEnergy(size1, size2) {
        const totalSize = size1 + size2;
        const asymmetry = Math.abs(size1 - size2);
        return this.params.internalLoop.sizePenalty * totalSize + 
               this.params.internalLoop.asymmetryPenalty * asymmetry;
    }
    
    getMultiLoopEnergy(branches, unpaired) {
        return this.params.multiLoop.initiation + 
               this.params.multiLoop.branch * branches +
               this.params.multiLoop.unpaired * unpaired;
    }
}

// Algoritmo de Nussinov - Maximización de pares de bases
class NussinovAlgorithm {
    constructor(minLoopSize = 3) {
        this.minLoopSize = minLoopSize;
        this.energyModel = new EnergyModel();
    }
    
    predict(sequence) {
        const n = sequence.length;
        this.sequence = sequence;
        
        // Matriz de programación dinámica D[i][j] (usando índices 1-based)
        this.D = Array(n + 1).fill().map(() => Array(n + 1).fill(0));
        this.traceback = Array(n + 1).fill().map(() => Array(n + 1).fill([]));
        this.steps = []; // Para almacenar los pasos
        
        // Inicializar casos base - diagonal
        for (let i = 1; i <= n; i++) {
            this.D[i][i] = 0;
            this.traceback[i][i] = [];
            this.steps.push({
                i: i,
                j: i,
                value: 0,
                arrows: [],
                calculation: `D(${i},${i}) = 0<br>Subsecuencia: "${sequence[i-1]}" (base única, no puede formar pares)`
            });
        }
        
        // Inicializar D(i,j) para i > j
        for (let i = 1; i <= n; i++) {
            for (let j = 1; j < i; j++) {
                this.D[i][j] = 0;
                this.traceback[i][j] = [];
            }
        }
        
        // Llenar matriz por diagonales
        for (let length = 1; length < n; length++) {
            for (let i = 1; i <= n - length; i++) {
                const j = i + length;
                let maxScore = 0;
                let bestOptions = [];
                
                // Generar el cálculo detallado
                let calculation = `<div class="calc-title">Calculando D(${i},${j}) para subsecuencia "${sequence.substring(i-1, j)}" (posiciones ${i} a ${j})</div>`;
                calculation += `<div class="math-section">`;
                calculation += `<strong>Fórmula:</strong> D(${i},${j}) = max { Opción 1, Opción 2, Opción 3, Opción 4 }<br><br>`;
                
                let options = [];
                
                // Opción 1: D(i,j-1) - base j no se empareja
                const opt1 = this.D[i][j-1];
                options.push({value: opt1, arrow: '←', type: 'left'});
                calculation += `<div class="calc-option">`;
                calculation += `<div class="calc-option-header">Opción 1: D(${i},${j-1})</div>`;
                calculation += `Base ${j} (${sequence[j-1]}) no se empareja<br>`;
                calculation += `D(${i},${j-1}) = ${opt1}<br>`;
                calculation += `<strong>Resultado: ${opt1}</strong>`;
                calculation += `</div>`;
                
                // Opción 2: D(i+1,j) - base i no se empareja
                let opt2 = 0;
                if (i + 1 <= j) {
                    opt2 = this.D[i + 1][j];
                    options.push({value: opt2, arrow: '↓', type: 'down'});
                    calculation += `<div class="calc-option">`;
                    calculation += `<div class="calc-option-header">Opción 2: D(${i+1},${j})</div>`;
                    calculation += `Base ${i} (${sequence[i-1]}) no se empareja<br>`;
                    calculation += `D(${i+1},${j}) = ${opt2}<br>`;
                    calculation += `<strong>Resultado: ${opt2}</strong>`;
                    calculation += `</div>`;
                } else {
                    calculation += `<div class="calc-option">`;
                    calculation += `<div class="calc-option-header">Opción 2: D(${i+1},${j})</div>`;
                    calculation += `D(${i+1},${j}) no existe (i+1 > j)<br>`;
                    calculation += `<strong>Resultado: 0</strong>`;
                    calculation += `</div>`;
                }
                
                // Opción 3: D(i+1,j-1) + α(r_i,r_j) - emparejar i con j
                let opt3 = 0;
                calculation += `<div class="calc-option">`;
                calculation += `<div class="calc-option-header">Opción 3: D(${i+1},${j-1}) + α(r_${i},r_${j})</div>`;
                calculation += `Emparejar bases ${i} y ${j}: ${sequence[i-1]}${i} con ${sequence[j-1]}${j}<br>`;
                
                if (j - i >= this.minLoopSize) {
                    const alpha = this.getAlpha(i, j);
                    const prevScore = (i + 1 <= j - 1) ? this.D[i + 1][j - 1] : 0;
                    calculation += `Distancia: ${j-i} (≥ ${this.minLoopSize} permitido)<br>`;
                    
                    if (alpha === 1) {
                        calculation += `Bases complementarias: ${sequence[i-1]}-${sequence[j-1]}<br>`;
                        calculation += `α(${i},${j}) = 1<br>`;
                    } else {
                        calculation += `Bases no complementarias: ${sequence[i-1]}-${sequence[j-1]}<br>`;
                        calculation += `α(${i},${j}) = 0<br>`;
                    }
                    
                    calculation += `D(${i+1},${j-1}) = ${prevScore}<br>`;
                    opt3 = prevScore + alpha;
                    calculation += `<strong>Resultado: ${prevScore} + ${alpha} = ${opt3}</strong>`;
                    options.push({value: opt3, arrow: '↘', type: 'diagonal', alpha: alpha});
                } else {
                    calculation += `Distancia: ${j-i} (< ${this.minLoopSize} no permitido)<br>`;
                    calculation += `<strong>Resultado: 0 (restricción de loop mínimo)</strong>`;
                }
                calculation += `</div>`;
                
                // Opción 4: Bifurcación - max_k D(i,k) + D(k+1,j)
                calculation += `<div class="calc-option">`;
                calculation += `<div class="calc-option-header">Opción 4: max sobre k de D(${i},k) + D(k+1,${j})</div>`;
                calculation += `Bifurcación en posición k:<br>`;
                let bifurcMax = 0;
                let bestK = -1;
                for (let k = i; k < j; k++) {
                    const bifurc = this.D[i][k] + this.D[k + 1][j];
                    calculation += `• k=${k}: D(${i},${k}) + D(${k+1},${j}) = ${this.D[i][k]} + ${this.D[k+1][j]} = ${bifurc}<br>`;
                    if (bifurc > bifurcMax) {
                        bifurcMax = bifurc;
                        bestK = k;
                    }
                }
                if (bestK !== -1) {
                    options.push({value: bifurcMax, arrow: `${bestK}`, type: 'bifurc', k: bestK});
                }
                calculation += `<strong>Máximo en k=${bestK}: ${bifurcMax}</strong>`;
                calculation += `</div>`;
                
                calculation += `</div>`;
                
                // Encontrar el valor máximo
                maxScore = Math.max(...options.map(o => o.value));
                
                // Obtener todas las flechas que llevan al máximo
                const arrows = options.filter(o => o.value === maxScore).map(o => o.arrow);
                bestOptions = options.filter(o => o.value === maxScore);
                
                calculation += `<div class="calc-final-result">`;
                calculation += `D(${i},${j}) = max { ${opt1}, ${opt2}, ${opt3}, ${bifurcMax} } = ${maxScore}<br>`;
                calculation += `Flechitas: ${arrows.join(', ')}`;
                calculation += `</div>`;
                
                this.D[i][j] = maxScore;
                this.traceback[i][j] = bestOptions;
                
                this.steps.push({
                    i: i,
                    j: j,
                    value: maxScore,
                    arrows: arrows,
                    calculation: calculation
                });
            }
        }
        
        // Obtener estructura mediante traceback
        const structure = this.performTraceback();
        const dotBracket = this.structureToDotBracket(structure, n);
        
        return {
            structure: structure,
            dotBracket: dotBracket,
            score: this.D[1][n],
            energy: null, // Nussinov no calcula energía
            algorithm: 'Nussinov',
            pairs: structure.length,
            steps: this.steps, // Incluir los pasos generados
            matrix: this.D
        };
    }
    
    // Función de score α(r_i,r_j)
    getAlpha(i, j) {
        const base1 = this.sequence[i - 1]; // Convertir a índice 0-based
        const base2 = this.sequence[j - 1]; // Convertir a índice 0-based
        const pair = base1 + base2;
        
        if (pair === "AU" || pair === "UA") return 1;
        if (pair === "GC" || pair === "CG") return 1;
        if (pair === "GU" || pair === "UG") return 1; // wobble pair
        return 0;
    }
    
    performTraceback() {
        const n = this.sequence.length;
        const structure = Array(n).fill('.');
        const pairs = [];
        
        this.traceRecursive(1, n, structure, pairs);
        return pairs;
    }
    
    traceRecursive(i, j, structure, pairs) {
        if (i >= j) return;
        
        const options = this.traceback[i][j];
        if (!options || options.length === 0) return;
        
        // Tomar la primera opción (en caso de empates)
        const option = options[0];
        
        if (option.type === 'left') {
            this.traceRecursive(i, j - 1, structure, pairs);
        } else if (option.type === 'down') {
            this.traceRecursive(i + 1, j, structure, pairs);
        } else if (option.type === 'diagonal') {
            if (option.alpha > 0) { // Solo si realmente forman un par
                structure[i - 1] = '('; // Convertir a índice 0-based
                structure[j - 1] = ')'; // Convertir a índice 0-based
                pairs.push([i - 1, j - 1]); // Convertir a índice 0-based
            }
            this.traceRecursive(i + 1, j - 1, structure, pairs);
        } else if (option.type === 'bifurc') {
            this.traceRecursive(i, option.k, structure, pairs);
            this.traceRecursive(option.k + 1, j, structure, pairs);
        }
    }
    
    structureToDotBracket(pairs, length) {
        const result = Array(length).fill('.');
        for (let [i, j] of pairs) {
            result[i] = '(';
            result[j] = ')';
        }
        return result.join('');
    }
}

// Algoritmo de Zuker - Minimización de energía libre (simplificado)
class ZukerAlgorithm {
    constructor(temperature = 37, minLoopSize = 3) {
        this.minLoopSize = minLoopSize;
        this.energyModel = new EnergyModel(temperature);
    }
    
    predict(sequence) {
        const n = sequence.length;
        this.sequence = sequence;
        
        // Para simplificar, usaremos una versión reducida que se basa en Nussinov
        // pero considera energías en lugar de solo contar pares
        this.W = Array(n).fill().map(() => Array(n).fill(0));
        
        // Llenar matriz considerando energías
        for (let length = this.minLoopSize + 2; length <= n; length++) {
            for (let i = 0; i <= n - length; i++) {
                const j = i + length - 1;
                
                let minEnergy = 0;
                
                // i no emparejado
                if (i + 1 <= j) {
                    minEnergy = this.W[i + 1][j];
                }
                
                // j no emparejado
                if (i <= j - 1) {
                    minEnergy = Math.min(minEnergy, this.W[i][j - 1]);
                }
                
                // i y j emparejados
                if (this.energyModel.canPair(sequence[i], sequence[j]) && j - i > this.minLoopSize) {
                    const pairEnergy = this.energyModel.getPairEnergy(sequence[i], sequence[j]);
                    const hairpinEnergy = this.energyModel.getHairpinEnergy(j - i - 1);
                    const innerValue = (i + 1 <= j - 1) ? this.W[i + 1][j - 1] : 0;
                    minEnergy = Math.min(minEnergy, innerValue + pairEnergy + hairpinEnergy);
                }
                
                // Bifurcación
                for (let k = i + 1; k < j; k++) {
                    minEnergy = Math.min(minEnergy, this.W[i][k] + this.W[k + 1][j]);
                }
                
                this.W[i][j] = minEnergy;
            }
        }
        
        // Traceback simplificado
        const structure = this.traceback(0, n - 1);
        const dotBracket = this.structureToDotBracket(structure, n);
        
        return {
            structure: structure,
            dotBracket: dotBracket,
            score: null,
            energy: this.W[0][n - 1],
            algorithm: 'Zuker',
            pairs: structure.length
        };
    }
    
    traceback(i, j) {
        const pairs = [];
        this.tracebackRecursive(i, j, pairs);
        return pairs;
    }
    
    tracebackRecursive(i, j, pairs) {
        if (i >= j) return;
        
        const currentEnergy = this.W[i][j];
        const epsilon = 1e-6;
        
        // Verificar casos
        if (i + 1 <= j && Math.abs(currentEnergy - this.W[i + 1][j]) < epsilon) {
            this.tracebackRecursive(i + 1, j, pairs);
        } else if (i <= j - 1 && Math.abs(currentEnergy - this.W[i][j - 1]) < epsilon) {
            this.tracebackRecursive(i, j - 1, pairs);
        } else if (this.energyModel.canPair(this.sequence[i], this.sequence[j]) && 
                   j - i > this.minLoopSize) {
            const pairEnergy = this.energyModel.getPairEnergy(this.sequence[i], this.sequence[j]);
            const hairpinEnergy = this.energyModel.getHairpinEnergy(j - i - 1);
            const innerValue = (i + 1 <= j - 1) ? this.W[i + 1][j - 1] : 0;
            if (Math.abs(currentEnergy - (innerValue + pairEnergy + hairpinEnergy)) < epsilon) {
                pairs.push([i, j]);
                this.tracebackRecursive(i + 1, j - 1, pairs);
                return;
            }
        }
        
        // Bifurcación
        for (let k = i + 1; k < j; k++) {
            if (Math.abs(currentEnergy - (this.W[i][k] + this.W[k + 1][j])) < epsilon) {
                this.tracebackRecursive(i, k, pairs);
                this.tracebackRecursive(k + 1, j, pairs);
                break;
            }
        }
    }
    
    structureToDotBracket(pairs, length) {
        const result = Array(length).fill('.');
        for (let [i, j] of pairs) {
            result[i] = '(';
            result[j] = ')';
        }
        return result.join('');
    }
}

// RNAfold Algorithm - Vienna RNA simplificado
class RNAfoldAlgorithm extends ZukerAlgorithm {
    constructor(temperature = 37, minLoopSize = 3) {
        super(temperature, minLoopSize);
    }
    
    predict(sequence) {
        const result = super.predict(sequence);
        result.algorithm = 'RNAfold';
        
        // Añadir correcciones específicas de Vienna RNA
        if (result.energy !== null) {
            result.energy += this.getEntropyCorrection(sequence, result.structure);
        }
        
        return result;
    }
    
    getEntropyCorrection(sequence, pairs) {
        // Corrección entrópica simplificada
        const temperature = this.energyModel.temperature;
        const correction = -temperature * 0.005 * pairs.length;
        return correction;
    }
}

// Visualizador de estructuras RNA con D3.js
class RNAVisualizer {
    constructor(svgElement) {
        this.svgElement = svgElement;
        this.svg = d3.select(svgElement);
        this.scale = 1;
        this.offsetX = 0;
        this.offsetY = 0;
        this.tooltip = null;
        this.createTooltip();
        this.setupZoom();
    }
    
    createTooltip() {
        this.tooltip = d3.select("body")
            .append("div")
            .attr("class", "tooltip")
            .style("opacity", 0)
            .style("position", "absolute")
            .style("background", "rgba(0, 0, 0, 0.8)")
            .style("color", "white")
            .style("padding", "8px")
            .style("border-radius", "4px")
            .style("font-size", "12px")
            .style("pointer-events", "none")
            .style("z-index", "1000");
    }

    setupZoom() {
        const zoom = d3.zoom()
            .scaleExtent([0.1, 3])
            .on("zoom", (event) => {
                this.mainGroup?.attr("transform", event.transform);
            });
        
        this.svg.call(zoom);
        this.zoomBehavior = zoom;
    }
    
    visualize(sequence, pairs, algorithm) {
        // Limpiar SVG
        this.svg.selectAll("*").remove();
        
        const svgWidth = this.svgElement.clientWidth || 800;
        const svgHeight = this.svgElement.clientHeight || 600;
        
        // Configurar dimensiones del SVG
        this.svg
            .attr("width", svgWidth)
            .attr("height", svgHeight)
            .attr("viewBox", `0 0 ${svgWidth} ${svgHeight}`);
        
        const n = sequence.length;
        
        // Crear grupo principal
        this.mainGroup = this.svg.append("g")
            .attr("class", "main-group");
        
        // Calcular estructura secundaria y posiciones
        const positions = this.calculateSecondaryStructureLayout(sequence, pairs, svgWidth, svgHeight);
        
        // Crear escalas de color para los nucleótidos
        const colorScale = d3.scaleOrdinal()
            .domain(['A', 'U', 'G', 'C'])
            .range(['#FF6B6B', '#4ECDC4', '#45B7D1', '#96CEB4']);
        
        // Dibujar backbone conectando nucleótidos consecutivos
        this.drawBackbone(positions);
        
        // Dibujar pares de bases con animación
        const pairLines = this.mainGroup.selectAll(".base-pair")
            .data(pairs)
            .enter()
            .append("line")
            .attr("class", "base-pair")
            .attr("x1", d => positions[d[0]].x)
            .attr("y1", d => positions[d[0]].y)
            .attr("x2", d => positions[d[1]].x)
            .attr("y2", d => positions[d[1]].y)
            .attr("stroke", d => {
                const pairType = sequence[d[0]] + sequence[d[1]];
                if (pairType === 'GC' || pairType === 'CG') {
                    return "#2C3E50";  // Fuerte
                } else if (pairType === 'AU' || pairType === 'UA') {
                    return "#E74C3C";  // Medio
                } else {
                    return "#F39C12";  // Débil (GU/UG)
                }
            })
            .attr("stroke-width", d => {
                const pairType = sequence[d[0]] + sequence[d[1]];
                if (pairType === 'GC' || pairType === 'CG') {
                    return 3;
                } else if (pairType === 'AU' || pairType === 'UA') {
                    return 2.5;
                } else {
                    return 2;
                }
            })
            .attr("stroke-dasharray", d => {
                const pairType = sequence[d[0]] + sequence[d[1]];
                if (pairType === 'GU' || pairType === 'UG') {
                    return "3,3";  // Línea punteada para pares débiles
                }
                return "none";
            })
            .attr("opacity", 0)
            .on("mouseover", (event, d) => {
                const pairType = sequence[d[0]] + sequence[d[1]];
                this.showTooltip(event, `${pairType} pair (${d[0]+1}-${d[1]+1})`);
                d3.select(event.currentTarget).attr("opacity", 1);
            })
            .on("mouseout", (event) => {
                this.hideTooltip();
                d3.select(event.currentTarget).attr("opacity", 0.8);
            });
        
        // Animar entrada de pares de bases
        pairLines
            .transition()
            .duration(1000)
            .delay((d, i) => i * 50)
            .attr("opacity", 0.8);
        
        // Dibujar nucleótidos
        const nucleotides = this.mainGroup.selectAll(".nucleotide-group")
            .data(positions)
            .enter()
            .append("g")
            .attr("class", "nucleotide-group")
            .attr("transform", d => `translate(${d.x}, ${d.y})`);
        
        // Círculos de nucleótidos
        nucleotides.append("circle")
            .attr("class", "nucleotide")
            .attr("r", 0)
            .attr("fill", d => colorScale(d.base))
            .attr("stroke", d => {
                if (d.inStem) return "#2C3E50";
                if (d.inLoop) return "#E67E22";
                return "#333";
            })
            .attr("stroke-width", d => d.inStem ? 3 : 2)
            .on("mouseover", (event, d) => {
                const structureInfo = d.inStem ? " (stem)" : d.inLoop ? " (loop)" : " (single)";
                this.showTooltip(event, `${d.base} (posición ${d.index + 1})${structureInfo}`);
                d3.select(event.currentTarget)
                    .transition()
                    .duration(200)
                    .attr("r", 16)
                    .attr("stroke-width", d.inStem ? 4 : 3);
            })
            .on("mouseout", (event, d) => {
                this.hideTooltip();
                d3.select(event.currentTarget)
                    .transition()
                    .duration(200)
                    .attr("r", d.inStem ? 14 : 12)
                    .attr("stroke-width", d.inStem ? 3 : 2);
            })
            .transition()
            .duration(800)
            .delay((d, i) => i * 30)
            .attr("r", d => d.inStem ? 14 : 12);
        
        // Texto de nucleótidos
        nucleotides.append("text")
            .attr("class", "nucleotide-text")
            .attr("text-anchor", "middle")
            .attr("dy", "0.35em")
            .attr("font-size", d => d.inStem ? "14px" : "12px")
            .attr("font-weight", "bold")
            .attr("fill", "white")
            .attr("opacity", 0)
            .text(d => d.base)
            .transition()
            .duration(800)
            .delay((d, i) => i * 30 + 400)
            .attr("opacity", 1);
        
        // Añadir números de posición (cada 10 nucleótidos)
        const positionNumbers = this.mainGroup.selectAll(".position-number")
            .data(positions.filter((d, i) => i % 10 === 0))
            .enter()
            .append("text")
            .attr("class", "position-number")
            .attr("x", d => d.x + 20)
            .attr("y", d => d.y - 20)
            .attr("text-anchor", "middle")
            .attr("font-size", "10px")
            .attr("font-weight", "bold")
            .attr("fill", "#666")
            .attr("opacity", 0)
            .text(d => d.index + 1)
            .transition()
            .duration(500)
            .delay(1500)
            .attr("opacity", 0.7);
        
        // Añadir título con información
        this.mainGroup.append("text")
            .attr("class", "structure-title")
            .attr("x", svgWidth / 2)
            .attr("y", 30)
            .attr("text-anchor", "middle")
            .attr("font-size", "16px")
            .attr("font-weight", "bold")
            .attr("fill", "currentColor")
            .attr("opacity", 0)
            .text(`Estructura ${algorithm} - ${pairs.length} pares de bases`)
            .transition()
            .duration(500)
            .delay(2000)
            .attr("opacity", 1);
        
        // Añadir leyenda
        this.addLegend(svgWidth, svgHeight);
        
        // Reset zoom
        this.resetView();
    }
    
    calculateSecondaryStructureLayout(sequence, pairs, svgWidth, svgHeight) {
        const n = sequence.length;
        const positions = [];
        const pairMap = new Map();
        
        // Crear mapa de pares
        pairs.forEach(([i, j]) => {
            pairMap.set(i, j);
            pairMap.set(j, i);
        });
        
        // Identificar bucles y stems
        const structures = this.identifyStructures(sequence, pairs, pairMap);
        
        // Calcular posiciones basadas en la estructura
        const padding = 50;
        const baseSpacing = 25;
        const stemSpacing = 30;
        
        let currentX = padding;
        let currentY = svgHeight / 2;
        
        for (let i = 0; i < n; i++) {
            const base = sequence[i];
            const partner = pairMap.get(i);
            
            if (partner !== undefined && i < partner) {
                // Inicio de un stem - crear estructura de horquilla
                const stemLength = this.calculateStemLength(i, partner, pairMap);
                const loopPositions = this.calculateHairpinLoop(i, partner, stemLength, currentX, currentY, baseSpacing);
                
                loopPositions.forEach((pos, idx) => {
                    const realIndex = i + idx;
                    if (realIndex < n) {
                        positions[realIndex] = {
                            x: pos.x,
                            y: pos.y,
                            base: sequence[realIndex],
                            index: realIndex,
                            inStem: pos.inStem,
                            inLoop: pos.inLoop
                        };
                    }
                });
                
                currentX += stemSpacing * 3;
                i = partner; // Saltar al final del par
            } else if (positions[i] === undefined) {
                // Nucleótido suelto
                positions[i] = {
                    x: currentX,
                    y: currentY,
                    base: base,
                    index: i,
                    inStem: false,
                    inLoop: false
                };
                currentX += baseSpacing;
            }
        }
        
        // Llenar posiciones faltantes
        for (let i = 0; i < n; i++) {
            if (!positions[i]) {
                positions[i] = {
                    x: currentX,
                    y: currentY,
                    base: sequence[i],
                    index: i,
                    inStem: false,
                    inLoop: false
                };
                currentX += baseSpacing;
            }
        }
        
        return positions;
    }
    
    identifyStructures(sequence, pairs, pairMap) {
        const structures = [];
        const visited = new Set();
        
        pairs.forEach(([i, j]) => {
            if (!visited.has(i) && !visited.has(j)) {
                const stem = this.traceStem(i, j, pairMap, visited);
                if (stem.length > 0) {
                    structures.push({
                        type: 'stem',
                        pairs: stem
                    });
                }
            }
        });
        
        return structures;
    }
    
    traceStem(start, end, pairMap, visited) {
        const stem = [];
        let i = start, j = end;
        
        while (i < j && pairMap.get(i) === j && !visited.has(i)) {
            stem.push([i, j]);
            visited.add(i);
            visited.add(j);
            i++;
            j--;
        }
        
        return stem;
    }
    
    calculateStemLength(start, end, pairMap) {
        let length = 0;
        let i = start, j = end;
        
        while (i < j && pairMap.get(i) === j) {
            length++;
            i++;
            j--;
        }
        
        return length;
    }
    
    calculateHairpinLoop(start, end, stemLength, startX, startY, spacing) {
        const positions = [];
        const totalLength = end - start + 1;
        const loopLength = totalLength - (stemLength * 2);
        
        // Calcular posiciones del stem izquierdo (5' -> 3')
        for (let i = 0; i < stemLength; i++) {
            positions[i] = {
                x: startX + i * spacing * 0.7,
                y: startY - i * spacing * 0.5,
                inStem: true,
                inLoop: false
            };
        }
        
        // Calcular posiciones del loop
        if (loopLength > 0) {
            const loopRadius = Math.max(30, loopLength * spacing * 0.3);
            const loopCenterX = startX + stemLength * spacing * 0.7 + loopRadius;
            const loopCenterY = startY - stemLength * spacing * 0.5;
            
            for (let i = 0; i < loopLength; i++) {
                const angle = (Math.PI * i) / (loopLength - 1) - Math.PI / 2;
                positions[stemLength + i] = {
                    x: loopCenterX + loopRadius * Math.cos(angle),
                    y: loopCenterY + loopRadius * Math.sin(angle),
                    inStem: false,
                    inLoop: true
                };
            }
        }
        
        // Calcular posiciones del stem derecho (3' -> 5')
        for (let i = 0; i < stemLength; i++) {
            const rightIndex = stemLength + loopLength + i;
            positions[rightIndex] = {
                x: startX + (stemLength - 1 - i) * spacing * 0.7 + spacing,
                y: startY - (stemLength - 1 - i) * spacing * 0.5 + spacing * 0.3,
                inStem: true,
                inLoop: false
            };
        }
        
        return positions;
    }
    
    drawBackbone(positions) {
        // Dibujar líneas del backbone conectando nucleótidos consecutivos
        for (let i = 0; i < positions.length - 1; i++) {
            this.mainGroup.append("line")
                .attr("x1", positions[i].x)
                .attr("y1", positions[i].y)
                .attr("x2", positions[i + 1].x)
                .attr("y2", positions[i + 1].y)
                .attr("stroke", "#ddd")
                .attr("stroke-width", 2)
                .attr("opacity", 0.6);
        }
    }
    
    addLegend(svgWidth, svgHeight) {
        const legend = this.svg.append("g")
            .attr("class", "legend")
            .attr("transform", `translate(20, ${svgHeight - 120})`);
        
        const legendData = [
            { base: 'A', color: '#FF6B6B', name: 'Adenina' },
            { base: 'U', color: '#4ECDC4', name: 'Uracilo' },
            { base: 'G', color: '#45B7D1', name: 'Guanina' },
            { base: 'C', color: '#96CEB4', name: 'Citosina' }
        ];
        
        const legendItems = legend.selectAll(".legend-item")
            .data(legendData)
            .enter()
            .append("g")
            .attr("class", "legend-item")
            .attr("transform", (d, i) => `translate(0, ${i * 25})`);
        
        legendItems.append("circle")
            .attr("r", 8)
            .attr("fill", d => d.color)
            .attr("stroke", "#333")
            .attr("stroke-width", 1);
        
        legendItems.append("text")
            .attr("x", 20)
            .attr("y", 4)
            .attr("font-size", "12px")
            .attr("fill", "currentColor")
            .text(d => `${d.base} - ${d.name}`);
    }
    
    zoomIn() {
        this.svg.transition().duration(300).call(
            this.zoomBehavior.scaleBy, 1.2
        );
    }
    
    zoomOut() {
        this.svg.transition().duration(300).call(
            this.zoomBehavior.scaleBy, 0.8
        );
    }
    
    resetView() {
        this.svg.transition().duration(500).call(
            this.zoomBehavior.transform,
            d3.zoomIdentity
        );
    }
    
    showTooltip(event, text) {
        this.tooltip
            .style("opacity", 0.9)
            .html(text)
            .style("left", (event.pageX + 10) + "px")
            .style("top", (event.pageY - 30) + "px");
    }
    
    hideTooltip() {
        this.tooltip.style("opacity", 0);
    }
    
    downloadSVG(filename = 'rna_structure.svg') {
        const svgData = new XMLSerializer().serializeToString(this.svgElement);
        const svgBlob = new Blob([svgData], { type: 'image/svg+xml;charset=utf-8' });
        const svgUrl = URL.createObjectURL(svgBlob);
        
        const downloadLink = document.createElement('a');
        downloadLink.href = svgUrl;
        downloadLink.download = filename;
        document.body.appendChild(downloadLink);
        downloadLink.click();
        document.body.removeChild(downloadLink);
        URL.revokeObjectURL(svgUrl);
    }
}

// Variables globales para el paso a paso de Nussinov
let nussinovStepData = null;
let nussinovCurrentStep = 0;
let nussinovMatrix = null;

// Funciones para el paso a paso de Nussinov
function setupNussinovSteps(result) {
    if (result.algorithm !== 'Nussinov' || !result.steps) {
        document.getElementById('nussinov-steps-card').style.display = 'none';
        return;
    }
    
    document.getElementById('nussinov-steps-card').style.display = 'block';
    nussinovStepData = result;
    nussinovCurrentStep = 0;
    
    initNussinovDisplay();
    initNussinovMatrix();
    generateNussinovSteps();
}

function initNussinovDisplay() {
    const sequence = nussinovStepData.sequence;
    const n = sequence.length;
    
    // Mostrar secuencia con espaciado
    let seqDisplay = '';
    let indDisplay = '';
    for (let i = 0; i < n; i++) {
        seqDisplay += sequence[i];
        indDisplay += (i + 1).toString().padStart(1, ' ');
    }
    
    document.getElementById('nussinov-sequence').textContent = seqDisplay;
    document.getElementById('nussinov-indices').textContent = indDisplay;
}

function initNussinovMatrix() {
    const sequence = nussinovStepData.sequence;
    const n = sequence.length;
    const table = document.getElementById('nussinov-matrix');
    table.innerHTML = '';
    
    nussinovMatrix = Array(n + 1).fill().map(() => Array(n + 1).fill(0));
    
    // Fila de encabezado con índices 1 a n
    const headerRow = document.createElement('tr');
    headerRow.innerHTML = '<th>D(i,j)</th><th></th>';
    for (let j = 1; j <= n; j++) {
        const th = document.createElement('th');
        th.textContent = j;
        headerRow.appendChild(th);
    }
    table.appendChild(headerRow);
    
    // Fila de secuencia
    const seqRow = document.createElement('tr');
    seqRow.innerHTML = '<th></th><th></th>';
    for (let j = 1; j <= n; j++) {
        const th = document.createElement('th');
        th.textContent = sequence[j-1];
        seqRow.appendChild(th);
    }
    table.appendChild(seqRow);
    
    // Filas de la matriz
    for (let i = 1; i <= n; i++) {
        const row = document.createElement('tr');
        const th1 = document.createElement('th');
        th1.textContent = i;
        const th2 = document.createElement('th');
        th2.textContent = sequence[i-1];
        row.appendChild(th1);
        row.appendChild(th2);
        
        for (let j = 1; j <= n; j++) {
            const cell = document.createElement('td');
            cell.id = `nussinov-cell-${i}-${j}`;
            
            const cellContent = document.createElement('div');
            cellContent.className = 'matrix-cell-content';
            
            const arrows = document.createElement('div');
            arrows.className = 'matrix-cell-arrows';
            arrows.id = `nussinov-arrows-${i}-${j}`;
            
            const value = document.createElement('div');
            value.className = 'matrix-cell-value';
            value.id = `nussinov-value-${i}-${j}`;
            
            cellContent.appendChild(arrows);
            cellContent.appendChild(value);
            cell.appendChild(cellContent);
            
            if (i === j) {
                cell.classList.add('matrix-diagonal');
            } else if (i > j) {
                cell.classList.add('matrix-invalid');
                value.textContent = '-';
            }
            row.appendChild(cell);
        }
        table.appendChild(row);
    }
}

function generateNussinovSteps() {
    // Los pasos ya están generados en el algoritmo
    updateNussinovDisplay();
}

function updateNussinovDisplay() {
    if (nussinovCurrentStep >= nussinovStepData.steps.length) {
        showNussinovResult();
        return;
    }
    
    const step = nussinovStepData.steps[nussinovCurrentStep];
    
    // Limpiar highlights anteriores
    document.querySelectorAll('.matrix-current').forEach(cell => {
        cell.classList.remove('matrix-current');
        if (!cell.classList.contains('matrix-diagonal') && !cell.textContent.includes('-')) {
            cell.classList.add('matrix-filled');
        }
    });
    
    // Actualizar celda
    const cell = document.getElementById(`nussinov-cell-${step.i}-${step.j}`);
    const value = document.getElementById(`nussinov-value-${step.i}-${step.j}`);
    const arrows = document.getElementById(`nussinov-arrows-${step.i}-${step.j}`);
    
    value.textContent = step.value;
    arrows.textContent = step.arrows.join(' ');
    cell.classList.add('matrix-current');
    
    nussinovMatrix[step.i][step.j] = step.value;
    
    // Actualizar display de cálculo
    document.getElementById('nussinov-calc-content').innerHTML = step.calculation;
    
    // Actualizar botones
    document.getElementById('nussinov-prevBtn').disabled = nussinovCurrentStep === 0;
    document.getElementById('nussinov-nextBtn').disabled = nussinovCurrentStep >= nussinovStepData.steps.length - 1;
}

function nextNussinovStep() {
    if (nussinovCurrentStep < nussinovStepData.steps.length) {
        nussinovCurrentStep++;
        updateNussinovDisplay();
    }
}

function previousNussinovStep() {
    if (nussinovCurrentStep > 0) {
        nussinovCurrentStep--;
        updateNussinovDisplay();
    }
}

function runAllNussinovSteps() {
    nussinovCurrentStep = nussinovStepData.steps.length;
    const n = nussinovStepData.sequence.length;
    
    for (let i = 1; i <= n; i++) {
        for (let j = i; j <= n; j++) {
            const cell = document.getElementById(`nussinov-cell-${i}-${j}`);
            const value = document.getElementById(`nussinov-value-${i}-${j}`);
            const arrows = document.getElementById(`nussinov-arrows-${i}-${j}`);
            
            if (i <= j) {
                const step = nussinovStepData.steps.find(s => s.i === i && s.j === j);
                if (step) {
                    value.textContent = step.value;
                    arrows.textContent = step.arrows.join(' ');
                    cell.classList.add('matrix-filled');
                }
            }
        }
    }
    
    showNussinovResult();
    document.getElementById('nussinov-calc-content').innerHTML = 
        '<div class="calc-final-result">Algoritmo completado. Número máximo de pares: ' + nussinovStepData.score + '</div>';
    document.getElementById('nussinov-prevBtn').disabled = false;
    document.getElementById('nussinov-nextBtn').disabled = true;
}

function resetNussinovSteps() {
    nussinovCurrentStep = 0;
    const n = nussinovStepData.sequence.length;
    nussinovMatrix = Array(n + 1).fill().map(() => Array(n + 1).fill(0));
    document.getElementById('nussinov-step-result').style.display = 'none';
    initNussinovMatrix();
    generateNussinovSteps();
}

function showNussinovResult() {
    document.getElementById('nussinov-step-result').style.display = 'block';
    document.getElementById('nussinov-total-pairs').textContent = nussinovStepData.score;
}

function toggleNussinovSteps() {
    const content = document.getElementById('steps-content');
    const icon = document.getElementById('toggle-icon');
    const text = document.getElementById('toggle-text');
    
    if (content.style.display === 'none') {
        content.style.display = 'block';
        icon.classList.add('rotated');
        text.textContent = 'Ocultar Pasos';
    } else {
        content.style.display = 'none';
        icon.classList.remove('rotated');
        text.textContent = 'Mostrar Pasos';
    }
}

// Clase principal de la aplicación
class RNAStructureApp {
    constructor() {
        this.currentResult = null;
        this.visualizer = null;
        this.initializeElements();
        this.attachEventListeners();
    }
    
    initializeElements() {
        this.elements = {
            exampleSelect: document.getElementById('example-select'),
            sequenceInput: document.getElementById('sequence-input'),
            sequenceInfo: document.getElementById('sequence-info'),
            methodRadios: document.querySelectorAll('input[name="method"]'),
            temperature: document.getElementById('temperature'),
            minLoop: document.getElementById('min-loop'),
            predictBtn: document.getElementById('predict-btn'),
            loadingSpinner: document.getElementById('loading-spinner'),
            resultsSection: document.getElementById('results-section'),
            errorMessage: document.getElementById('error-message'),
            errorText: document.getElementById('error-text'),
            structureSvg: document.getElementById('structure-svg'),
            statsList: document.getElementById('stats-list'),
            dotBracketOutput: document.getElementById('dot-bracket-output'),
            zoomInBtn: document.getElementById('zoom-in'),
            zoomOutBtn: document.getElementById('zoom-out'),
            resetViewBtn: document.getElementById('reset-view'),
            downloadSvgBtn: document.getElementById('download-svg'),
            downloadDotBracketBtn: document.getElementById('download-dotbracket'),
            downloadJsonBtn: document.getElementById('download-json')
        };
        
        this.visualizer = new RNAVisualizer(this.elements.structureSvg);
    }
    
    attachEventListeners() {
        // Event listeners con verificación de existencia
        if (this.elements.exampleSelect) {
            this.elements.exampleSelect.addEventListener('change', (e) => this.loadExample(e.target.value));
        }
        
        if (this.elements.sequenceInput) {
            this.elements.sequenceInput.addEventListener('input', () => this.updateSequenceInfo());
        }
        
        if (this.elements.predictBtn) {
            this.elements.predictBtn.addEventListener('click', () => this.predictStructure());
        }
        
        // Controles de visualización
        if (this.elements.zoomInBtn) {
            this.elements.zoomInBtn.addEventListener('click', () => this.visualizer.zoomIn());
        }
        if (this.elements.zoomOutBtn) {
            this.elements.zoomOutBtn.addEventListener('click', () => this.visualizer.zoomOut());
        }
        if (this.elements.resetViewBtn) {
            this.elements.resetViewBtn.addEventListener('click', () => this.visualizer.resetView());
        }
        
        // Descargas
        if (this.elements.downloadSvgBtn) {
            this.elements.downloadSvgBtn.addEventListener('click', () => this.downloadSVG());
        }
        if (this.elements.downloadDotBracketBtn) {
            this.elements.downloadDotBracketBtn.addEventListener('click', () => this.downloadDotBracket());
        }
        if (this.elements.downloadJsonBtn) {
            this.elements.downloadJsonBtn.addEventListener('click', () => this.downloadJSON());
        }
        
        // Toggle para pasos de Nussinov
        const toggleStepsBtn = document.getElementById('toggle-steps');
        if (toggleStepsBtn) {
            toggleStepsBtn.addEventListener('click', toggleNussinovSteps);
        }
    }
    
    loadExample(exampleKey) {
        if (exampleKey && RNA_DATA.examples[exampleKey]) {
            const example = RNA_DATA.examples[exampleKey];
            this.elements.sequenceInput.value = example.sequence;
            this.updateSequenceInfo();
            this.hideError();
        }
    }
    
    updateSequenceInfo() {
        const rawSequence = this.elements.sequenceInput.value;
        const sequence = RNAValidator.normalizeSequence(rawSequence);
        
        if (sequence.length > 0) {
            const stats = RNAValidator.getSequenceStats(sequence);
            this.elements.sequenceInfo.textContent = 
                ` (${stats.length} nt, GC: ${stats.gcContent}%)`;
        } else {
            this.elements.sequenceInfo.textContent = '';
        }
    }
    
    async predictStructure() {
        const rawSequence = this.elements.sequenceInput.value;
        const sequence = RNAValidator.normalizeSequence(rawSequence);
        
        // Validación
        if (!this.validateInput(sequence)) return;
        
        // UI de carga
        this.setLoading(true);
        this.hideError();
        
        try {
            // Obtener parámetros
            const selectedMethod = document.querySelector('input[name="method"]:checked');
            const method = selectedMethod ? selectedMethod.value : 'nussinov';
            const temperature = parseFloat(this.elements.temperature.value) || 37;
            const minLoop = parseInt(this.elements.minLoop.value) || 3;
            
            // Ejecutar algoritmo
            let algorithm;
            switch (method) {
                case 'nussinov':
                    algorithm = new NussinovAlgorithm(minLoop);
                    break;
                case 'zuker':
                    algorithm = new ZukerAlgorithm(temperature, minLoop);
                    break;
                case 'rnafold':
                    algorithm = new RNAfoldAlgorithm(temperature, minLoop);
                    break;
                default:
                    algorithm = new NussinovAlgorithm(minLoop);
            }
            
            // Simular delay para mostrar loading
            await new Promise(resolve => setTimeout(resolve, 800));
            
            const result = algorithm.predict(sequence);
            this.currentResult = { ...result, sequence, method, temperature, minLoop };
            
            this.displayResults();
            
        } catch (error) {
            console.error('Error en predicción:', error);
            this.showError(`Error en predicción: ${error.message}`);
        } finally {
            this.setLoading(false);
        }
    }
    
    validateInput(sequence) {
        if (sequence.length === 0) {
            this.showError('Por favor ingrese una secuencia RNA');
            return false;
        }
        
        if (!RNAValidator.isValidSequence(sequence)) {
            this.showError('Secuencia inválida. Solo se permiten nucleótidos A, U, G, C');
            return false;
        }
        
        if (!RNAValidator.validateLength(sequence)) {
            this.showError('La secuencia debe tener entre 10 y 200 nucleótidos');
            return false;
        }
        
        return true;
    }
    
    displayResults() {
        if (!this.currentResult) return;
        
        const { sequence, structure, dotBracket, algorithm, score, energy, pairs } = this.currentResult;
        
        // Configurar paso a paso de Nussinov si es necesario
        setupNussinovSteps(this.currentResult);
        
        // Mostrar visualización
        this.visualizer.visualize(sequence, structure, algorithm);
        
        // Mostrar estadísticas
        this.displayStatistics();
        
        // Mostrar dot-bracket
        this.elements.dotBracketOutput.textContent = this.formatDotBracket(sequence, dotBracket);
        
        // Mostrar sección de resultados
        this.elements.resultsSection.classList.remove('hidden');
        
        // Scroll suave a resultados
        this.elements.resultsSection.scrollIntoView({ behavior: 'smooth' });
    }
    
    displayStatistics() {
        const { sequence, algorithm, score, energy, pairs, temperature, minLoop } = this.currentResult;
        const stats = RNAValidator.getSequenceStats(sequence);
        
        let statisticsHTML = `
            <div class="stat-item">
                <span class="stat-label">Algoritmo</span>
                <span class="stat-value">${algorithm}</span>
            </div>
            <div class="stat-item">
                <span class="stat-label">Longitud</span>
                <span class="stat-value">${stats.length} nt</span>
            </div>
            <div class="stat-item">
                <span class="stat-label">Contenido GC</span>
                <span class="stat-value">${stats.gcContent}%</span>
            </div>
            <div class="stat-item">
                <span class="stat-label">Pares de bases</span>
                <span class="stat-value">${pairs}</span>
            </div>
        `;
        
        if (score !== null) {
            statisticsHTML += `
            <div class="stat-item">
                <span class="stat-label">Score (pares máx.)</span>
                <span class="stat-value">${score}</span>
            </div>
            `;
        }
        
        if (energy !== null) {
            statisticsHTML += `
            <div class="stat-item">
                <span class="stat-label">Energía libre (kcal/mol)</span>
                <span class="stat-value" style="color: ${energy < 0 ? 'var(--color-success)' : 'var(--color-warning)'}">
                    ${energy.toFixed(2)}
                </span>
            </div>
            `;
        }
        
        statisticsHTML += `
            <div class="stat-item">
                <span class="stat-label">Temperatura</span>
                <span class="stat-value">${temperature}°C</span>
            </div>
            <div class="stat-item">
                <span class="stat-label">Loop mínimo</span>
                <span class="stat-value">${minLoop} nt</span>
            </div>
        `;
        
        this.elements.statsList.innerHTML = statisticsHTML;
    }
    
    formatDotBracket(sequence, dotBracket) {
        let result = '';
        const lineLength = 60;
        
        for (let i = 0; i < sequence.length; i += lineLength) {
            const seqLine = sequence.substring(i, i + lineLength);
            const dotLine = dotBracket.substring(i, i + lineLength);
            
            result += seqLine + '\n';
            result += dotLine + '\n';
            result += '\n';
        }
        
        return result.trim();
    }
    
    setLoading(loading) {
        if (loading) {
            this.elements.predictBtn.classList.add('loading');
            this.elements.predictBtn.disabled = true;
            this.elements.loadingSpinner.classList.remove('hidden');
        } else {
            this.elements.predictBtn.classList.remove('loading');
            this.elements.predictBtn.disabled = false;
            this.elements.loadingSpinner.classList.add('hidden');
        }
    }
    
    showError(message) {
        this.elements.errorText.textContent = message;
        this.elements.errorMessage.classList.remove('hidden');
        this.elements.resultsSection.classList.add('hidden');
    }
    
    hideError() {
        this.elements.errorMessage.classList.add('hidden');
    }
    
    downloadSVG() {
        if (this.visualizer && this.currentResult) {
            const filename = `rna_structure_${this.currentResult.algorithm.toLowerCase()}.svg`;
            this.visualizer.downloadSVG(filename);
        }
    }
    
    downloadDotBracket() {
        if (!this.currentResult) return;
        
        const content = this.formatDotBracket(this.currentResult.sequence, this.currentResult.dotBracket);
        this.downloadFile(content, `rna_structure_${this.currentResult.algorithm.toLowerCase()}.txt`, 'text/plain');
    }
    
    downloadJSON() {
        if (!this.currentResult) return;
        
        const data = {
            ...this.currentResult,
            timestamp: new Date().toISOString(),
            parameters: {
                temperature: this.currentResult.temperature,
                minLoop: this.currentResult.minLoop
            }
        };
        
        const content = JSON.stringify(data, null, 2);
        this.downloadFile(content, `rna_structure_${this.currentResult.algorithm.toLowerCase()}.json`, 'application/json');
    }
    
    downloadFile(content, filename, mimeType) {
        const blob = new Blob([content], { type: mimeType });
        const url = URL.createObjectURL(blob);
        
        const a = document.createElement('a');
        a.href = url;
        a.download = filename;
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
    }
}

// Inicializar aplicación cuando el DOM esté listo
document.addEventListener('DOMContentLoaded', () => {
    console.log('Inicializando aplicación RNA Structure...');
    try {
        const app = new RNAStructureApp();
        console.log('Aplicación inicializada correctamente');
        
        // Verificar elementos críticos
        const criticalElements = ['example-select', 'sequence-input', 'predict-btn'];
        for (let id of criticalElements) {
            const element = document.getElementById(id);
            if (!element) {
                console.error(`Elemento crítico no encontrado: ${id}`);
            } else {
                console.log(`Elemento encontrado: ${id}`);
            }
        }
    } catch (error) {
        console.error('Error al inicializar aplicación:', error);
    }
});