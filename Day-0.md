

### Introduction
For this course, we will utilize workspaces provided by [Coder](https://coder.com/), a cloud-based development environment that allows you to code and execute code remotely. It provides a web-based IDE and terminal interface accessible from any device with a web browser. Coder workspaces are hosted on a remote server, specifically on [deNBI](https://cloud.denbi.de/), enabling you to access your development environment from anywhere. Each user is allocated a workspace with 5 cores and 100GB of RAM.

> </br> ℹ️ We recommend using [Google Chrome](https://www.google.com/chrome/) to access Coder workspaces. <br/> </br>

### Access your workspaces

Start by visiting the URL provided by the course organizers. You'll need to sign in using your credentials.

<p align="center">
   <img src="images/day0-1.png" width="50%" height="50%">
</p>

After signing in, you will be directed to your Coder dashboard, where you can manage your workspaces.

<p align="center">
   <img src="images/day0-2.png" width="50%" height="50%">
</p>

### Connect to a Workspace

Click on the workspace with the name **aegenomics** to access its details, including name, description, and status.

<p align="center">
   <img src="images/day0-3.png" width="100%" height="50%">
</p>

On the workspace details page, you will see a top bar with several buttons, including:

   - **VS Code Desktop**: Opens a new tab in your browser and launches the VS Code desktop application, installing the Coder remote extension for desktop access.
   - **VS Code Web**: Opens a new tab in your browser and launches the VS Code web application for browser-based access (recommended).
   - **Terminal**: Opens a new tab in your browser and launches a terminal application for browser-based access.
   - 
<p align="center">
   <img src="images/day0-4.png" width="50%" height="50%">
</p>

### Using VS Code Web

Click the **VS Code Web** button to access the VS Code web application. The first time you access your workspace, you may be asked to trust the authors of the files in the folder.

<p align="center">
   <img src="images/day0-5.png" width="50%" height="50%">
</p>

After clicking **Yes, I trust the authors**, you will enter the VS Code web application. Explore the welcome page, configure the appearance of the application, or follow a tutorial. You can skip this step by closing the welcome page.

<p align="center">
   <img src="images/day0-6.png" width="50%" height="50%">
</p>

### Opening a Terminal

To open a terminal, click on the bottom-left buttons:

<p align="center">
   <img src="images/day0-7.png" width="100%" height="50%">
</p>


<p align="center">
   <img src="images/day0-8.png" width="25%" height="50%">
</p>

and then click on the **TERMINAL** tab:

<p align="center">
   <img src="images/day0-9.png" width="50%" height="50%">
</p>

Use the buttons on the right side to split, open, or close new terminals.

<p align="center">
   <img src="images/day0-10.png" width="25%" height="50%">
</p>

### File Explorer, Search, and Command Palette

On the left panel, you can access the file explorer, search, git, extensions, and other tools.
<p align="center">
   <img src="images/day0-11.png" width="50%" height="50%">
</p>

To open the command palette, press **Ctrl+Shift+P** or **Cmd+Shift+P**. This tool allows you to access all available commands, extensions, settings, and more.

<p align="center">
   <img src="images/day0-12.png" width="50%" height="50%">
</p>

### Install Other Extension

Some extensions required for the course are pre-installed. You can check the installed extensions by clicking on the **Extensions** button on the left panel. If you want to install additional extensions, click on the **Extensions** button and search for the desired extension. Click **Install** to add it.

### Using the R Extension

The R extension is pre-installed, making VS Code behave like RStudio. In a terminal, enter the following command to open an R session:

```bash
conda activate r
radian
```

This opens an R session attached to the terminal.

<p align="center">
   <img src="images/day0-13.png" width="50%" height="50%">
</p>

To create a new R file, click the **File** button in the top-left corner and select **New File**. Save the file as **test.R**. You can run the code by pressing **Ctrl+Enter** or **Cmd+Enter**, just like in RStudio.

<p align="center">
   <img src="images/day0-14.png" width="100%" height="50%">
</p>

This guide should help you get started with your Coder workspace for the course.

### Course directory structure

During the course we will use two main folders:

- **~/course/data**: This folder is read-only and contains all the necessary data for the course, including the reference genomes, fastq data, and other files.
- **~/course/wdir**: This folder is writable and would be the directory that you should use during the course as the contents are permanent across sessions.

### Conda environments

All the programs and packages that we will use during the course are installed in conda environments. You can activate the environments by running the following command in the terminal:

```bash
conda activate day1
```

To deactivate the environment, run:

```bash
conda deactivate
```
