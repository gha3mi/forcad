title: Connect an agent
category: Start

1. Open a project. Use **Project → Folder** to check or set its working folder.
2. Open **Assistant** in the title bar (**Ctrl+Shift+A**). In **Agent**, choose an installed provider. ForCAD Studio can discover Codex CLI, OpenCode CLI, Claude Code CLI, and Ollama. To use Ollama, start its local service and choose an installed model. Studio connects automatically.
3. Choose a **Model**. In OpenCode, **Provider default** leaves the choice to OpenCode. Where the provider exposes **Effort**, choose the reasoning effort for your request. If an agent or model is missing, check its installation, sign-in, or local service, then click the circular **Refresh available agents and models** button.
4. Enable **Studio tools**. Choose **Ask for approval** to review proposed project changes.
5. Ask “What geometry is in my open project?” and press **Enter**. Open **Details** under **Activity** to check which tools ran and read the results. **Shift+Enter** inserts a line break.

Compare the returned objects with **Scene**. For an empty project the answer should show zero patches. If the reply contains no inspection result, check **Studio tools** and the model's tool support before requesting a change. Then [approve a first edit](first-edit.html).

For text-only questions, turn off **Studio tools**. Choose a tool-capable model for live edits and a vision-capable model for images. If a saved model or effort is unavailable, refresh the list and choose a replacement before sending.

Studio uses Ollama’s local service on this computer. Select an installed local model. Cloud models and custom server addresses are unavailable through this connection.
