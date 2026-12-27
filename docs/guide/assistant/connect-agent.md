title: Connect an agent

1. Open a project. Use **Project → Folder** to check or set its working folder.
2. Open **Assistant** in the title bar. In **Agent**, choose an installed provider. ForCAD Studio can discover Codex CLI, OpenCode CLI, Claude Code CLI, and Ollama. To use Ollama, start its local service and choose an installed model. Studio connects automatically.
3. Choose a **Model**. In OpenCode, **Provider default** leaves the choice to OpenCode. Where the provider exposes **Effort**, choose the reasoning effort for your request. If an agent or model is missing, check its installation, sign-in, or local service, then click the circular **Refresh available agents and models** button.
4. Enable **Studio tools**. Choose **Ask for approval** to review proposed project changes.
5. Ask “What geometry is in my open project?” and press **Enter**. Open **Details** under **Activity** to check which tools ran and read the results. **Shift+Enter** inserts a line break.

<figure class="doc-figure" markdown="1">

[![Assistant with Codex CLI, GPT-5, Studio tools enabled and Ask for approval selected](../../media/assistant-agent.webp)](../../media/assistant-agent.webp)

<figcaption>Codex CLI with an OpenAI model that supports image input. The available models depend on the selected agent.</figcaption>
</figure>

For text-only questions, turn off **Studio tools**. Choose a tool-capable model for live edits and a vision-capable model for images. If a saved model or effort is unavailable, refresh the list and choose a replacement before sending.

Studio uses Ollama’s local service on this computer. Select an installed local model. Cloud models and custom server addresses are unavailable through this connection.
