# 🚀 Guía de Publicación en GitHub Pages

## Pasos para publicar tu aplicación RNA Structure Prediction

### 1. Crear Repositorio en GitHub

1. Ve a [GitHub.com](https://github.com) e inicia sesión
2. Haz clic en "New" o "+" para crear un nuevo repositorio
3. Nombra tu repositorio: `rna-structure-prediction` (o el nombre que prefieras)
4. Deja la descripción: "Predicción de estructuras secundarias de RNA con algoritmos de bioinformática"
5. Asegúrate de que sea **público** (para GitHub Pages gratuito)
6. **NO** inicialices con README, .gitignore o licencia (ya los tenemos)
7. Haz clic en "Create repository"

### 2. Conectar tu repositorio local

Copia la URL de tu repositorio (debería ser algo como `https://github.com/tu-usuario/rna-structure-prediction.git`)

En tu terminal, ejecuta:

```bash
# Agregar el repositorio remoto
git remote add origin https://github.com/tu-usuario/rna-structure-prediction.git

# Verificar que se agregó correctamente
git remote -v

# Cambiar a rama main (GitHub usa main por defecto)
git branch -M main

# Subir tu código por primera vez
git push -u origin main
```

### 3. Habilitar GitHub Pages

1. Ve a tu repositorio en GitHub
2. Haz clic en **Settings** (configuraciones)
3. Scroll hacia abajo hasta **Pages** en el menú lateral
4. En **Source**, selecciona "GitHub Actions"
5. Haz clic en **Save**

### 4. Configurar el Action (Ya está listo)

El archivo `.github/workflows/deploy.yml` ya está configurado para:
- Detectar cambios en la rama `main`
- Desplegar automáticamente a GitHub Pages
- Servir tu aplicación en `https://tu-usuario.github.io/rna-structure-prediction/`

### 5. Comandos útiles para futuras actualizaciones

#### Opción A: Script automático (Windows)
```bash
# Ejecutar el script de despliegue
./deploy.bat
```

#### Opción B: Script automático (Linux/Mac)
```bash
# Hacer ejecutable el script
chmod +x deploy.sh

# Ejecutar el script
./deploy.sh
```

#### Opción C: Comandos manuales
```bash
# Agregar cambios
git add .

# Commitear con mensaje
git commit -m "Descripción de tus cambios"

# Subir a GitHub
git push origin main
```

### 6. Verificar el despliegue

1. Ve a la pestaña **Actions** en tu repositorio GitHub
2. Verás el workflow "Deploy to GitHub Pages" ejecutándose
3. Cuando termine (círculo verde ✅), tu sitio estará listo
4. Visita: `https://tu-usuario.github.io/rna-structure-prediction/`

### 7. Personalizar tu README

Edita el `README.md` para cambiar:
- Reemplaza "tu-usuario" con tu username real de GitHub
- Agrega tu nombre en la sección de autores
- Actualiza el enlace del demo en vivo

### 8. Agregar capturas de pantalla (Opcional)

1. Toma screenshots de tu aplicación
2. Guárdalos en la carpeta `screenshots/`
3. Actualiza el README con los nombres correctos de las imágenes

### 9. Configuración de dominio personalizado (Opcional)

Si tienes un dominio propio:
1. Crea un archivo `CNAME` en la raíz del proyecto
2. Escribe tu dominio dentro: `midominio.com`
3. Configura los DNS de tu dominio para apuntar a GitHub Pages

## 🎉 ¡Felicidades!

Tu aplicación de predicción de estructura secundaria de RNA ahora está publicada y accesible desde cualquier lugar del mundo.

## 🔧 Solución de problemas

### Error: "Permission denied"
- Verifica que tengas permisos de escritura en el repositorio
- Asegúrate de estar autenticado en GitHub

### Error: "Repository not found"
- Verifica que la URL del repositorio sea correcta
- Asegúrate de que el repositorio sea público

### La página no se actualiza
- Espera unos minutos, GitHub Pages puede tardar
- Verifica que el Action se haya ejecutado correctamente
- Limpia el cache del navegador (Ctrl+F5)

### El sitio muestra un error 404
- Verifica que el archivo `index.html` esté en la raíz del proyecto
- Asegúrate de que la rama `main` tenga todos los archivos

## 📞 Soporte

Si tienes problemas, puedes:
1. Revisar la documentación oficial de [GitHub Pages](https://pages.github.com/)
2. Buscar en [GitHub Community](https://github.community/)
3. Revisar los logs en la pestaña Actions de tu repositorio
