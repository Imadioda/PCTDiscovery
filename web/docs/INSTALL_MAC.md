# Tester sur Mac
1. Décompresser PCTDiscovery_Research_Atlas.zip (double-clic).
2. Ouvrir Terminal et lancer, si le ZIP a été téléchargé dans Téléchargements :
   ```bash
   cd ~/Downloads/PCTDiscovery_Research_Atlas
   bash web/Launch_Atlas.command
   ```
   Le navigateur s’ouvre sur un port local disponible. Laisser le terminal ouvert ; Ctrl-C pour arrêter. Nécessite seulement Python 3 ; aucun modèle, clé, compte, ni installation npm.
3. Premier parcours : Canvas/UMAP 3D → choisir LUAD → Normal → sélectionner un échantillon. Comparer avec Differential Expression → LUAD_lung (critères anatomiques supplémentaires). Dans Gene Networks, sélectionner PubTator ou GNN. Les hypothèses GNN n’ont pas de PMID de confirmation.

# Ajouter au dépôt sans écraser ses propres modifications
Le ZIP est un complément ; il ne remplace pas le dépôt scientifique. Copier web/ et, si souhaité, .github/workflows/research-atlas.yml à la racine du dépôt. README.md à la racine du ZIP est la version basée sur a4eea87 ; si votre README a changé, reporter uniquement le paragraphe « Interactive Research Atlas ». Créer une branche locale dédiée. Ne pas aplatir les dossiers. Ne pas committer node_modules, dist ou les matrices. Le site se reconstruit avec npm ci && npm run build dans web/. Le ZIP contient dist pour un essai immédiat. Consulter DEPLOYMENT.md avant mise en ligne.
