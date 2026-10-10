#!/usr/bin/env bash
# Save all finished work with git and push it to GitHub.
# Run from the project root on the HPC:  bash publish_github.sh
set -euo pipefail
cd ~/lungcancer-copd-rg

# 1. Keep large files out of git
touch .gitignore
while IFS= read -r line; do
  [ -z "$line" ] && continue
  grep -qxF "$line" .gitignore || echo "$line" >> .gitignore
done < gitignore_additions.txt
rm -f gitignore_additions.txt

# 2. Stage everything else
git add -A

# 3. Safety check: refuse to continue if any staged file is over 50 MB
big=$(git diff --cached --name-only -z | xargs -0 -r du -m 2>/dev/null | awk '$1>50{print $2}')
if [ -n "$big" ]; then
  echo "STOP: these staged files are over 50 MB (GitHub limit is 100 MB):"
  echo "$big"
  echo "Send this output to Claude before continuing."
  exit 1
fi
echo "Files to be committed:"
git diff --cached --stat | tail -15

# 4. Commit
git commit -m "Population structure (PCA, ADMIXTURE K=2-6), paper figures, README, LICENSE" || echo "(nothing new to commit)"

# 5. Push (remote must already be set: git remote add origin git@github.com:USERNAME/lungcancer-copd-rg.git)
if git remote get-url origin >/dev/null 2>&1; then
  git branch -M main
  git push -u origin main
else
  echo "No GitHub remote yet. Create the empty repo on github.com, then run:"
  echo "  git remote add origin git@github.com:YOUR_USERNAME/lungcancer-copd-rg.git"
  echo "  git branch -M main && git push -u origin main"
fi
