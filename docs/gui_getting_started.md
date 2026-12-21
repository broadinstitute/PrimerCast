# Getting Started with the PrimerCast GUI

This guide walks you through downloading the code from GitHub and launching the graphical interface on **Mac** or **Windows**.

> **No-install option:** a hosted version of this GUI runs on Google Cloud Run (project
> `sabeti-adapt`). It is **public (no login)** and **shared**, and results are **not
> retained** between sessions/redeploys — download anything you want to keep. Ask the team
> for the current URL (see [`../terraform/README.md`](../terraform/README.md)). Use the
> local install below if you need persistence, privacy, or offline use.

---

## Prerequisites

You need two things installed before starting:

1. **Git** -- to download the code
2. **Conda** (via Miniforge) -- to install Python and dependencies

### Install Git

**Mac:** Open **Terminal** (search "Terminal" in Spotlight). Type `git --version`. If not installed, macOS will prompt you to install the Command Line Tools -- follow the prompts.

**Windows:** Download and install [Git for Windows](https://gitforwindows.org/). Use all default settings. After installation, open **Git Bash** from the Start menu.

### Install Conda (Miniforge)

Miniforge is a lightweight installer for conda. Download it from [github.com/conda-forge/miniforge](https://github.com/conda-forge/miniforge#miniforge3).

**Mac:** Choose the macOS **arm64 (Apple Silicon)** or **x86_64 (Intel)** version depending on your Mac. Open Terminal and run: `bash Miniforge3-MacOSX-arm64.sh` (or the Intel filename). Follow the prompts, then restart Terminal.

**Windows:** Download the **Windows x86_64** installer from the same page. Double-click the `.exe` and follow the prompts. After installation, open **Miniforge Prompt** from the Start menu.

Verify conda is installed by typing:
```bash
conda --version
```

---

## Step 1: Download the code

Open your terminal (**Terminal** on Mac, **Miniforge Prompt** on Windows) and run:

```bash
git clone https://github.com/broadinstitute/PrimerCast.git
cd PrimerCast
```

This downloads the entire project into a folder called `PrimerCast`.

---

## Step 2: Create the environment and install

```bash
conda env create -f environment.yml
conda activate primercast
pip install -e ".[gui]"
```

This installs Python, all scientific dependencies, and the GUI libraries. It may take several minutes the first time.

---

## Step 3: Launch the GUI

```bash
streamlit run gui/app.py
```

After a few seconds, you should see output like:

```
  You can now view your Streamlit app in your browser.

  Local URL: http://localhost:8501
```

Your web browser should open automatically. If it doesn't, open your browser and go to **http://localhost:8501**.

---

## Stopping the GUI

Go back to the terminal and press **Ctrl+C** to stop the server.

---

## How the local GUI differs from the hosted site

The local GUI runs the same code as the hosted site, and Design, Evaluate, Past Results,
the virus map and NCBI fetches work the same way. A few things depend on services the
hosted site has and a local install does not:

| Feature | Hosted site | Local install |
|---------|-------------|---------------|
| Results | Lost on redeploy | Kept in `runs/` (or `PRIMERCAST_DATA_DIR`) |
| Upload limit | 32 MB per file (compress larger files) | 200 MB per file |
| Report a problem | Sent to the team | Saved under `error_reports/` for you to email us |
| Monitor emails | Sent from the PrimerCast address | Needs your own email account (see below) |
| Scheduled monitors | Run by a Google Cloud job | Run by a daily `cron` job on your computer |

### Setting up Monitor emails locally

Monitor reports are emailed, so the local GUI needs an account to send from. Copy
`workflows/params.txt.template` to `params.txt` in the project folder and fill in:

```
EMAIL_SENDER = you@gmail.com
EMAIL_PASSWORD = your-app-password
```

For Gmail, use an [app password](https://support.google.com/accounts/answer/185833), not
your normal password. For another provider, also set `SMTP_HOST`, `SMTP_PORT` and, if the
login differs from the sender, `SMTP_USER`. Keep these in `params.txt` rather than in
`PRIMERCAST_EMAIL_*` environment variables: scheduled runs come from `cron`, which does
not see your terminal's environment, and read `params.txt` instead.

### Scheduled monitors

When you save a schedule, the GUI adds one line to your `crontab` that runs
`adapt monitor-dispatch` every day at midnight. Your computer has to be on (and awake)
then; a run that is missed is picked up at the next midnight it is. Check the line with
`crontab -l`, and its output in `monitor_schedules/dispatch.log`.

**macOS:** if the project folder is under Desktop, Documents or Downloads, macOS blocks
`cron` from reading it until you give `cron` Full Disk Access: System Settings → Privacy
& Security → Full Disk Access → **+**, press **Cmd+Shift+G**, enter `/usr/sbin/cron`, and
turn it on. Alternatively, keep the project folder somewhere else, such as your home
folder.

---

## Returning after the first time

After initial setup, you only need two commands to relaunch:

```bash
conda activate primercast
streamlit run gui/app.py
```

(Run these from inside the `PrimerCast` folder.)

---

## Troubleshooting

**`conda: command not found`** -- Restart your terminal after installing Miniforge. On Windows, make sure you're using **Miniforge Prompt**, not regular Command Prompt.

**`git: command not found`** -- On Mac, run `xcode-select --install`. On Windows, make sure you installed Git for Windows and are using Git Bash or Miniforge Prompt.

**`streamlit: command not found`** -- Make sure you ran `pip install -e ".[gui]"` and that the conda environment is active (`conda activate primercast`).

**Browser doesn't open** -- Manually navigate to `http://localhost:8501` in your browser.

**Environment creation is slow** -- A few minutes is normal for the first install. If it sits at "Solving environment" for much longer, your conda is older than 23.10 and uses its slow classic solver; press Ctrl+C and run `conda env create --solver=libmamba -f environment.yml` instead.

**An older `qprimer-designer` environment** -- Environments made before the rename may lack tools added since (`gget` for NCBI fetches and Monitor, `datasets` for the virus map). Create a fresh one with `conda env create -f environment.yml`, or update it with `conda env update -n qprimer-designer -f environment.yml`.
