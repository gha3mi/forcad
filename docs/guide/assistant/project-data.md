title: Where Assistant data goes

The project working folder keeps the saved conversation and its references alongside your design. Choose **Project → Folder** to check which folder is active.

| Item | Where ForCAD Studio keeps it |
| --- | --- |
| Model and meshes | The project’s `.fcad` file |
| Explicitly saved chats | `.forcad/chats.ini` in the working folder |
| Copies of attached files | `.forcad/references/` in the working folder |
| Captured viewport images | `.forcad/screenshots/` in the working folder |

ForCAD Studio adds a Git ignore rule inside its private `.forcad` folder. A ZIP archive or a folder copy can still include chats, attachments, and screenshots. Share the `.fcad` file to send just the saved model.

## What goes to an agent

The selected agent receives your message and the context you supply. Studio tools can return information about the open design. A viewport capture excludes the Assistant conversation. In [Team mode](configure-team.html), the two reviewers receive the current message and their role instructions.

Changing agents starts a fresh conversation with the new provider. The earlier messages stay visible in Studio. The same applies when switching services within OpenCode, including switching to or from **Provider default**. When the destination matters, select a specific service and model.

When Studio supplies history instead of resuming an agent session, it sends up to 1 MiB of recent, complete exchanges for that destination. Older messages remain in the transcript. Studio marks shortened replies. Ask for the missing part if a lead reply exceeds 15,000 bytes or a reviewer proposal exceeds 4,000 bytes.

Each agent controls its own file access, network permissions and retention. Turning off **Studio tools** closes the connection to the live design. Check your agent’s permissions separately before opening a sensitive project. Deleting a saved chat removes the local entry only.
