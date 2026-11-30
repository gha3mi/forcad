title: AI Assistant
ordered_subpage: connect-agent.md
ordered_subpage: first-edit.md
ordered_subpage: attach-context.md
ordered_subpage: review-edits.md
ordered_subpage: configure-team.md
ordered_subpage: roles-and-skills.md
ordered_subpage: save-chat.md
ordered_subpage: reopen-chat.md
ordered_subpage: delete-chat.md
ordered_subpage: project-data.md

Use an agent to inspect the open model, build geometry from dimensions or a reference drawing, or edit and mesh an existing design. The agent needs a model that supports tool calls to work on the live project.

## Try it on a model

1. [Connect an agent](connect-agent.html), choose **Tools: Live**, and select **Ask for approval**.
2. [Approve your first edit](first-edit.html) on the bundled Head project. You can check the rotation in the viewport and undo it.
3. For a construction task, start an empty project, set the units to millimeters, and ask “Create a 40 × 20 × 10 mm box named Block. Measure its volume.” The expected result is 8,000 mm³.

## Give the agent context

[Attach files, a selection, or a viewport image](attach-context.html). A dimensioned drawing gives the agent a reference for scale. Choose a vision-capable model for an image and specify which dimensions it may infer. [Where Assistant data goes](project-data.html) explains what is saved in the project folder and what is sent to the provider.

## Control edits and conversations

| Task | Guide |
| --- | --- |
| Inspect a change before it runs, stop work, or undo an edit | [Review a tool request](review-edits.html) |
| Use several agents to plan and review one modeling task | [Configure a team](configure-team.html) · [Agent roles and skills](roles-and-skills.html) |
| Return to previous work | [Save a chat](save-chat.html) · [Reopen a chat](reopen-chat.html) · [Delete a saved chat](delete-chat.html) |
