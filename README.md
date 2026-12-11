# Idées Design

Carnet d'idées de design de Thomas Lefevre : objets imprimés en 3D, déco, typographie.
Site : https://mrthomaslef.github.io/idees-design/

- `data/idees.json` : la liste des idées (+ `data/embedded_data.js` pour l'usage hors-ligne).
- `idees/<id>/` : images, vue 3D interactive et fichiers STL de chaque idée.

Ajouter une idée = un dossier `idees/<id>/` + une entrée dans `data/idees.json`, puis régénérer `embedded_data.js` :
`python3 -c "import json;d=json.load(open('data/idees.json'));open('data/embedded_data.js','w').write('window.IDEES_DATA='+json.dumps(d,ensure_ascii=False)+';\n')"`
