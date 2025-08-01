#!/bin/bash

# Script para desplegar la aplicación RNA Structure Prediction a GitHub Pages

echo "🧬 Desplegando RNA Structure Prediction App..."

# Verificar que estamos en la rama correcta
git branch

# Agregar cambios si los hay
echo "📝 Agregando cambios..."
git add .

# Verificar si hay cambios para commitear
if git diff --staged --quiet; then
    echo "✅ No hay cambios para commitear"
else
    echo "💾 Commiteando cambios..."
    git commit -m "Update: $(date '+%Y-%m-%d %H:%M:%S')"
fi

# Push a GitHub
echo "🚀 Subiendo a GitHub..."
git push origin main

echo "✅ Despliegue completado!"
echo "🌐 Tu aplicación estará disponible en: https://tu-usuario.github.io/rna-structure-prediction/"
echo "⏱️  Puede tomar unos minutos en estar activa"
