# Análisis de Implementación de Algoritmos de Predicción de Estructura de RNA

## Resumen Ejecutivo

La aplicación web de predicción de estructura de RNA presenta **problemas críticos** en la implementación de los algoritmos prometidos (RNAfold, Nussinov, Zuker, CONTRAfold). Ninguno de estos métodos está correctamente implementado, y el sistema utiliza únicamente un algoritmo greedy básico independientemente del método seleccionado por el usuario.

## Problemas Identificados

### 1. **Falta de Implementación Diferenciada**
- Los métodos RNAfold, Nussinov, Zuker y CONTRAfold están listados como opciones
- **Problema**: Todos utilizan el mismo algoritmo interno (`findOptimalPairs`)
- **Impacto**: Los usuarios creen estar usando diferentes algoritmos científicos, pero obtienen el mismo resultado

### 2. **Ausencia de Programación Dinámica**
- **Algoritmos requeridos**: Nussinov y Zuker requieren programación dinámica O(n³)
- **Implementación actual**: Usa algoritmo greedy O(n²) 
- **Consecuencia**: Resultados subóptimos y no científicamente válidos

### 3. **Modelo Termodinámico Simplificado**
- **Requerido**: Modelo completo con loops, stacking, bulges, multiloops
- **Actual**: Solo considera pares de bases básicos (GC: 3.4, AU: 2.1, GU: 1.3)
- **Limitación**: No refleja la complejidad real del plegamiento de RNA

### 4. **Falta de Diferenciación de Objetivos**
- **Nussinov**: Debe maximizar número de pares de bases
- **Zuker/RNAfold**: Debe minimizar energía libre
- **CONTRAfold**: Debe usar modelos probabilísticos con machine learning
- **Actual**: Todos usan el mismo criterio de selección greedy

## Implementaciones Correctas Requeridas

### Algoritmo de Nussinov
```javascript
// Matriz de programación dinámica
function nussinov(sequence) {
    const n = sequence.length;
    const dp = Array(n).fill(null).map(() => Array(n).fill(0));
    
    // Recurrencia: M[i,j] = max(
    //   M[i+1,j],           // i no emparejado
    //   M[i,j-1],           // j no emparejado  
    //   M[i+1,j-1] + δ(i,j), // i,j emparejados
    //   max_k{M[i,k] + M[k+1,j]} // bifurcación
    // )
    
    for (let length = 4; length <= n; length++) {
        for (let i = 0; i <= n - length; i++) {
            const j = i + length - 1;
            // Implementar recurrencia completa aquí
        }
    }
    return dp[0][n-1];
}
```

### Algoritmo de Zuker
```javascript
// Matrices W y V para minimización de energía
function zuker(sequence) {
    const n = sequence.length;
    const W = Array(n).fill(null).map(() => Array(n).fill(Infinity));
    const V = Array(n).fill(null).map(() => Array(n).fill(Infinity));
    
    // W[i,j] = min(
    //   W[i+1,j],
    //   W[i,j-1], 
    //   V[i,j],
    //   min_k{W[i,k] + W[k+1,j]}
    // )
    
    // V[i,j] = min(
    //   eH(i,j),              // hairpin
    //   eS(i,j) + V[i+1,j-1], // stacking
    //   VBI(i,j),             // bulge/interior
    //   VM(i,j)               // multiloop
    // )
    
    // Implementar recurrencias completas
}
```

### RNAfold (Vienna RNA)
```javascript
// Debe implementar el modelo termodinámico completo de Turner
function rnafold(sequence) {
    // Usar parámetros termodinámicos de Turner 2004
    // Implementar todas las contribuciones energéticas:
    // - Stacking pairs
    // - Hairpin loops
    // - Bulge loops  
    // - Interior loops
    // - Multiloops
    // - Dangling ends
}
```

### CONTRAfold
```javascript
// Modelo log-lineal condicional
function contrafold(sequence) {
    // Implementar:
    // 1. Extracción de características
    // 2. Modelo probabilístico entrenado
    // 3. Predicción discriminativa
    // 4. No requiere parámetros termodinámicos
}
```

## Recomendaciones de Corrección

### Prioridad Alta
1. **Implementar programación dinámica real** para Nussinov y Zuker
2. **Diferenciar métodos** según la selección del usuario
3. **Agregar matrices de recurrencia** específicas para cada algoritmo
4. **Implementar traceback** para recuperar estructura óptima

### Prioridad Media
1. **Expandir modelo termodinámico** con loops y stacking
2. **Agregar validación científica** comparando con herramientas conocidas
3. **Implementar manejo de pseudonodos** (opcional)
4. **Optimizar rendimiento** para secuencias largas

### Prioridad Baja
1. **Integrar APIs reales** (Vienna RNA Web Services)
2. **Agregar más métodos** (Mfold, RNAstructure)
3. **Implementar predicción ensemble**
4. **Agregar soporte para RNA modificado**

## Validación Recomendada

### Casos de Prueba
```javascript
// Secuencias de prueba con estructuras conocidas
const testCases = [
    {
        name: "tRNA Phe",
        sequence: "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA",
        expectedStructure: "(((((((..((((.........)))).(((((.......))))).....(((((.......))))))))))))....",
        method: "all"
    },
    // Más casos de prueba...
];
```

### Métricas de Validación
- **Sensibilidad**: Fracción de pares correctos predichos
- **Especificidad**: Fracción de pares predichos que son correctos  
- **MCC**: Coeficiente de correlación de Matthews
- **Comparación con RNAfold real**: Usando Vienna RNA Package

## Tiempo Estimado de Corrección

- **Nussinov básico**: 1-2 días
- **Zuker simplificado**: 3-4 días  
- **RNAfold completo**: 1-2 semanas
- **CONTRAfold**: 2-3 semanas (requiere modelo ML)
- **Validación completa**: 1 semana

## Conclusión

La implementación actual es **científicamente incorrecta** y engañosa para los usuarios. Se requiere una reescritura significativa para cumplir con los estándares científicos esperados. La prioridad debe ser implementar al menos Nussinov y Zuker correctamente antes de considerar métodos más avanzados.

---
*Análisis realizado el 1 de agosto de 2025*