# WSL Setup Guide for Windows Users

## What is WSL?
WSL (Windows Subsystem for Linux) lets you run Linux commands on Windows. This pipeline runs best on Linux/WSL.

---

## Step 1: Check if WSL is Installed

Open **PowerShell** (search "PowerShell" in Start menu) and run:
```powershell
wsl --version
```

**If you see version info** → WSL is installed, skip to Step 3.

**If you see an error** → Continue to Step 2.

---

## Step 2: Install WSL

In PowerShell (run as Administrator):
```powershell
wsl --install
```

This installs WSL with Ubuntu. Restart your computer when prompted.

After restart, Ubuntu will open and ask you to create a username and password.

---

## Step 3: Open WSL

Option A: Search "Ubuntu" in Start menu
Option B: Type `wsl` in PowerShell or Command Prompt

---

## Step 4: Install Python in WSL

```bash
# Update packages
sudo apt update && sudo apt upgrade -y

# Install Python and pip
sudo apt install python3 python3-pip python3-venv -y

# Verify installation
python3 --version
pip3 --version
```

---

## Step 5: Set Up the Analysis

```bash
# Navigate to your Windows files (D: drive example)
cd /mnt/d/

# Or C: drive
cd /mnt/c/Users/YourName/Documents/

# Create project folder
mkdir unichromatinization-analysis
cd unichromatinization-analysis

# Create virtual environment
python3 -m venv venv
source venv/bin/activate

# Install dependencies
pip install -r requirements.txt
```

---

## Step 6: Run the Analysis

```bash
# Make sure virtual environment is active
source venv/bin/activate

# Run scripts in order
python scripts/01_differential_expression_analysis.py
python scripts/02_venn_diagram_generator.py
python scripts/03_chromatin_gene_analysis.py
python scripts/04_candidate_gene_filter.py
python scripts/05_create_summary_figures.py

# Or run all at once
python run_analysis.py
```

---

## Accessing Windows Files from WSL

Your Windows drives are mounted under `/mnt/`:
- C: drive → `/mnt/c/`
- D: drive → `/mnt/d/`

Example:
```bash
# Access your Downloads folder
cd /mnt/c/Users/YourName/Downloads/

# Copy a file to current directory
cp /mnt/c/Users/YourName/Downloads/data.csv .
```

---

## Quick Reference

| Task | Command |
|------|---------|
| Open WSL | `wsl` in PowerShell |
| Check Python | `python3 --version` |
| Activate venv | `source venv/bin/activate` |
| Deactivate venv | `deactivate` |
| Go to C: drive | `cd /mnt/c/` |
| List files | `ls -la` |
| Current directory | `pwd` |

---

## Troubleshooting

**"Permission denied"**
```bash
chmod +x script.py  # Make script executable
```

**"Module not found"**
```bash
pip install module_name
```

**WSL runs slow**
- Keep files inside WSL (`~/projects/`) rather than `/mnt/c/` for better performance
