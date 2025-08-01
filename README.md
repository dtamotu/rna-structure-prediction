# Predicción de Estructura Secundaria de RNA

Una aplicación web interactiva para predecir estructuras secundarias de RNA utilizando algoritmos de bioinformática computacional.

## 🧬 Características

### Algoritmos Implementados
- **Nussinov**: Maximización de pares de bases con visualización paso a paso
- **Zuker**: Minimización de energía libre (modelo simplificado)
- **RNAfold**: Vienna RNA Package (parámetros completos)

### Visualización Avanzada
- **D3.js**: Visualización interactiva de estructuras secundarias
- **Layout de estructura real**: Muestra stems, loops y bulbos
- **Animaciones**: Entrada secuencial de nucleótidos y pares de bases
- **Interactividad**: Zoom, pan, tooltips informativos

### Paso a Paso del Algoritmo de Nussinov
- **Matriz interactiva**: Visualización completa del llenado D(i,j)
- **Cálculos detallados**: Explicación de cada paso del algoritmo
- **Controles de navegación**: Avanzar, retroceder, ejecutar todo
- **Fórmula matemática**: Ecuación de recurrencia completa

## 🚀 Demo en Vivo

[Ver aplicación](https://tu-usuario.github.io/rna-structure-prediction/)

## 📱 Capturas de Pantalla

### Interfaz Principal
![Interfaz Principal](screenshots/main-interface.png)

### Visualización de Estructura
![Visualización](screenshots/structure-visualization.png)

### Paso a Paso de Nussinov
![Nussinov Steps](screenshots/nussinov-steps.png)

## 🛠️ Tecnologías Utilizadas

- **HTML5**: Estructura semántica
- **CSS3**: Diseño responsive y animaciones
- **JavaScript ES6+**: Lógica de aplicación
- **D3.js v7**: Visualización de datos
- **GitHub Pages**: Hosting

## 📖 Algoritmos de Referencia

### Nussinov (1978)
Algoritmo de programación dinámica que maximiza el número de pares de bases complementarias.

**Ecuación de recurrencia:**
```
D(i,j) = max {
    D(i,j-1),                    // j no emparejado
    D(i+1,j),                    // i no emparejado  
    D(i+1,j-1) + α(r_i,r_j),     // i,j emparejados
    max_k { D(i,k) + D(k+1,j) }   // bifurcación
}
```

### Zuker & Stiegler (1981)
Minimización de energía libre utilizando parámetros termodinámicos.

### Vienna RNA Package
Implementación completa con parámetros experimentales actualizados.

## 🧪 Ejemplos Incluidos

- **tRNA (Phe)**: 76 nucleótidos - estructura clásica de trébol
- **5S rRNA**: 120 nucleótidos - componente de la subunidad ribosomal grande
- **microRNA**: 83 nucleótidos - precursor con estructura de horquilla

## 📊 Funcionalidades

### Entrada
- Secuencias de 10-200 nucleótidos
- Validación automática (A, U, G, C)
- Ejemplos precargados
- Parámetros configurables (temperatura, loop mínimo)

### Salida
- Estructura secundaria visualizada
- Notación dot-bracket
- Estadísticas de emparejamiento
- Descarga en múltiples formatos (SVG, JSON, TXT)

### Interactividad
- Zoom y pan en visualización
- Tooltips con información detallada
- Controles de visualización
- Navegación paso a paso (Nussinov)

## 🎯 Uso Educativo

Esta aplicación está diseñada para:
- **Estudiantes**: Aprender algoritmos de bioinformática
- **Investigadores**: Análisis rápido de estructuras
- **Educadores**: Demostrar conceptos de estructura de RNA

## 🔬 Validación Científica

Los algoritmos implementados siguen las publicaciones originales:
- Nussinov, R. & Jacobson, A.B. (1980)
- Zuker, M. & Stiegler, P. (1981)
- Hofacker, I.L. et al. (1994) - Vienna RNA Package

## 🤝 Contribuciones

Las contribuciones son bienvenidas. Por favor:

1. Fork el proyecto
2. Crea una rama para tu feature (`git checkout -b feature/nueva-caracteristica`)
3. Commit tus cambios (`git commit -am 'Agregar nueva característica'`)
4. Push a la rama (`git push origin feature/nueva-caracteristica`)
5. Abre un Pull Request

## 📄 Licencia

Este proyecto está bajo la Licencia MIT - ver el archivo [LICENSE](LICENSE) para detalles.

## 👥 Autores

- **Tu Nombre** - *Desarrollo inicial* - [TuUsuario](https://github.com/tu-usuario)

## 🙏 Agradecimientos

- Algoritmos basados en trabajos pioneros de Nussinov, Zuker y Vienna RNA Package
- D3.js por la librería de visualización
- GitHub Pages por el hosting gratuito

---

## 📚 Referencias Científicas

1. Nussinov, R., & Jacobson, A. B. (1980). Fast algorithm for predicting the secondary structure of single-stranded RNA. Proceedings of the National Academy of Sciences, 77(11), 6309-6313.

2. Zuker, M., & Stiegler, P. (1981). Optimal computer folding of large RNA sequences using thermodynamics and auxiliary information. Nucleic acids research, 9(1), 133-148.

3. Hofacker, I. L., Fontana, W., Stadler, P. F., Bonhoeffer, L. S., Tacker, M., & Schuster, P. (1994). Fast folding and comparison of RNA secondary structures. Monatshefte für Chemie/Chemical Monthly, 125(2), 167-188.
