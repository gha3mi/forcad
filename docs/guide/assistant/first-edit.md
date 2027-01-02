title: Approve your first edit
category: Start

Rotate a model in your open project by 15 degrees, then restore its original orientation with Undo. You will need a [connected agent](connect-agent.html) with tool calling available.

1. In a new practice project, [create a 4 × 2 × 1 box](../studio/create-a-box.html) at the World origin. Choose **View → Top** and note the direction of the long edges.
2. Open **Assistant** in the title bar. Enable **Studio tools** and choose **Ask for approval**.
3. Send the following message.

   > Rotate the whole model 15 degrees about the world Z axis. Keep the camera in place.

4. Read the **ForCAD Studio approval** request. Check that the transform targets the whole scene, the axis is Z, and the angle is 15 degrees. Choose **Allow once**. If the proposed values differ, choose **Deny** and clarify your request.
5. In the top view the long edges now slope 15° from World X. The camera axes stay fixed. Use **Highlight** on the result to locate the affected geometry. Choose **Undo** on that result to restore the original orientation.
