@echo off
REM Script para desplegar la aplicación RNA Structure Prediction a GitHub Pages

echo 🧬 Desplegando RNA Structure Prediction App...

REM Verificar que estamos en la rama correcta
git branch

REM Agregar cambios si los hay
echo 📝 Agregando cambios...
git add .

REM Commitear cambios si los hay
echo 💾 Commiteando cambios...
git commit -m "Update: %date% %time%"

REM Push a GitHub
echo 🚀 Subiendo a GitHub...
git push origin main

echo ✅ Despliegue completado!
echo 🌐 Tu aplicación estará disponible en: https://tu-usuario.github.io/rna-structure-prediction/
echo ⏱️  Puede tomar unos minutos en estar activa

pause
