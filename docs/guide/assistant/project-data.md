title: Where Assistant data goes
category: Data and history

Before asking about a private design, check **Project → Folder**, the selected agent and the model. Studio uses the project's working folder for local chat files. The agent determines what it can access and where it sends data.

## Files in the working folder

| Item | Location | When sharing |
| --- | --- | --- |
| Editable project | `.fcad` | Includes geometry, meshes, formulas, appearance and embedded texture images. Inspect the design before sharing it. |
| [Saved chats](save-chat.html) | `.forcad/chats.ini` | Conversation entries are separate from the model. |
| Attached files | `.forcad/references/` | May include copies of original drawings and other references. |
| Viewport captures | `.forcad/screenshots/` | Can show the geometry, annotations, textures and environment visible at capture time. |

Studio adds a Git ignore rule inside `.forcad`. This does not encrypt the folder or exclude it from ZIP archives or ordinary folder copies. Send the `.fcad` file alone when the recipient needs only the editable model. [Personal workspace preferences](../studio/save-project.html#what-stays-on-this-computer) stay on your computer.

## What goes to an agent

- **Lead agent.** The lead receives your message and the [context you attach](attach-context.html). **Studio tools** allows requests for live project information, including selections and object details. A viewport capture excludes the Assistant panel.
- **Reviewers.** In [Team mode](configure-team.html), Studio sends the current message and role instructions to each reviewer. Check both destinations before enabling Team.
- **Permissions.** Turning off **Studio tools** closes the live design connection. Each agent has its own file access, network permissions and retention settings. Review those separately. [Approving a Studio edit](review-edits.html) controls that action alone.

## Switching providers and reusing history

Changing agents starts a fresh conversation with the new provider. The earlier messages stay visible in Studio. The same applies when switching services within OpenCode, including switching to or from **Provider default**. Choose a specific service and model when the destination matters.

When Studio supplies history instead of resuming an agent session, it sends up to 1 MiB of recent, complete exchanges for that destination. Older messages remain in the transcript. Studio marks shortened replies. Ask for the missing part if a lead reply exceeds 15,000 bytes or a reviewer proposal exceeds 4,000 bytes.

[Deleting a saved chat](delete-chat.html) removes the local entry. Check separately for retained attachments, exported files and any copies held by the agent or provider.
